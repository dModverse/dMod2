// Rcpp-side infrastructure shared by the two exported trust-region kernels,
// trust_kernel.cpp and trustL1_kernel.cpp: argument parsing for bounds and
// parscale, iteration reporting, the per-iteration trace buffers, and the objfun
// callback wrapper.
//
// The numerical core is in trust_subproblem.h, which is free of Rcpp and can be
// tested as plain LAPACK code. This header contains the parts required by the
// interface to R.

#ifndef DMOD_TRUST_DRIVER_H
#define DMOD_TRUST_DRIVER_H

#include <Rcpp.h>
#include <vector>
#include <string>
#include <limits>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <algorithm>

namespace dmod { namespace trust_driver {

using namespace Rcpp;

const double kInf = std::numeric_limits<double>::infinity();

// Named entries are assigned by name; an unnamed vector is filled with the first
// element.
inline void fill_bound(Nullable<NumericVector> nv, std::vector<double>& out,
                       const CharacterVector& parnames, int K) {
  if (nv.isNull()) return;
  NumericVector v(nv);
  if (v.size() == 0) return;
  if (v.hasAttribute("names")) {
    CharacterVector vn = v.names();
    for (int j = 0; j < v.size(); ++j) {
      std::string nm = as<std::string>(vn[j]);
      for (int i = 0; i < K; ++i)
        if (as<std::string>(parnames[i]) == nm) { out[i] = v[j]; break; }
    }
  } else {
    std::fill(out.begin(), out.end(), v[0]);
  }
}

inline void fill_parscale(Nullable<NumericVector> nv, std::vector<double>& ps,
                          int K, const char* who) {
  if (nv.isNull()) return;
  NumericVector v(nv);
  if (v.size() != K) stop("%s: parscale and parinit not same length", who);
  for (int i = 0; i < K; ++i) {
    if (!(v[i] > 0)) stop("%s: parscale not all positive", who);
    if (!std::isfinite(v[i]) || !std::isfinite(1.0 / v[i]))
      stop("%s: parscale or 1/parscale not all finite", who);
    ps[i] = v[i];
  }
}

// Moves an iterate off any active bound, so that the affine scaling stays
// non-degenerate. Corresponds to fides' make_non_degenerate.
inline void push_interior(int K, std::vector<double>& z,
                          const std::vector<double>& lb,
                          const std::vector<double>& ub) {
  const double macheps = std::numeric_limits<double>::epsilon();
  for (int i = 0; i < K; ++i) {
    const double eps = 100.0 * macheps * std::max(1.0, std::fabs(z[i]));
    const bool fl = std::isfinite(lb[i]), fu = std::isfinite(ub[i]);
    if (fl && fu && ub[i] - lb[i] <= 2.0 * eps) { z[i] = 0.5 * (lb[i] + ub[i]); continue; }
    if (fu && ub[i] - z[i] < eps) z[i] = ub[i] - eps;
    if (fl && z[i] - lb[i] < eps) z[i] = lb[i] + eps;
  }
}

// printIter console output and the traceFile CSV.
struct Reporter {
  bool          printIter = false;
  int           iter_width = 1;
  std::string   path;
  std::ofstream ofs;
  int           K = 0;
  const CharacterVector* parnames = nullptr;

  void init(bool print, int iterlim, Nullable<CharacterVector> traceFile,
            int K_, const CharacterVector& names) {
    printIter  = print;
    iter_width = static_cast<int>(std::to_string(iterlim).size());
    K          = K_;
    parnames   = &names;
    if (traceFile.isNotNull()) {
      CharacterVector tf(traceFile);
      if (tf.size() > 0) path = as<std::string>(tf[0]);
    }
  }
  void operator()(int it, double v, const NumericVector& x, bool head) {
    if (printIter)
      Rcpp::Rcout << "Iteration: " << std::setw(iter_width) << it
                  << "      Objective value: " << v << "\n";
    if (path.empty()) return;
    if (head) {
      ofs.open(path.c_str());
      ofs << "Iteration,Obj";
      for (int i = 0; i < K; ++i) ofs << "," << as<std::string>((*parnames)[i]);
      ofs << "\n";
    }
    ofs << std::setprecision(15) << it << "," << v;
    for (int i = 0; i < K; ++i) ofs << "," << x[i];
    ofs << "\n";
  }
  ~Reporter() { if (ofs.is_open()) ofs.close(); }
};

// Per-iteration trace buffers. Every vector contains exactly one entry per
// completed iteration, as required by `attach`.
struct Blather {
  std::vector<double> argpath, argtry;
  std::vector<std::string> steptype, stepback, hsource;
  std::vector<int>    accept;
  std::vector<double> r, rho, valpath, valtry, preddiff, stepnorm;

  void attach(List& result, int n, int K, const CharacterVector& parnames,
              bool minimize) const {
    NumericMatrix argpath_M(n, K), argtry_M(n, K);
    for (int it = 0; it < n; ++it)
      for (int c = 0; c < K; ++c) {
        argpath_M(it, c) = argpath[(std::size_t) it * K + c];
        argtry_M (it, c) = argtry [(std::size_t) it * K + c];
      }
    argpath_M.attr("dimnames") = List::create(R_NilValue, parnames);
    argtry_M.attr("dimnames")  = List::create(R_NilValue, parnames);

    CharacterVector steptype_out(steptype.size()), stepback_out(stepback.size());
    for (std::size_t i = 0; i < steptype.size(); ++i) steptype_out[i] = steptype[i];
    for (std::size_t i = 0; i < stepback.size(); ++i) stepback_out[i] = stepback[i];

    LogicalVector accept_out(accept.size());
    for (std::size_t i = 0; i < accept.size(); ++i) accept_out[i] = (accept[i] != 0);

    NumericVector preddiff_out(preddiff.size());
    for (std::size_t i = 0; i < preddiff.size(); ++i)
      preddiff_out[i] = minimize ? preddiff[i] : -preddiff[i];

    result["argpath"]  = argpath_M;
    result["argtry"]   = argtry_M;
    result["steptype"] = steptype_out;
    result["stepback"] = stepback_out;
    result["accept"]   = accept_out;
    result["r"]        = NumericVector(r.begin(), r.end());
    result["rho"]      = NumericVector(rho.begin(), rho.end());
    result["valpath"]  = NumericVector(valpath.begin(), valpath.end());
    result["valtry"]   = NumericVector(valtry.begin(), valtry.end());
    result["preddiff"] = preddiff_out;
    result["stepnorm"] = NumericVector(stepnorm.begin(), stepnorm.end());

    if (!hsource.empty()) {  // Hessian source per iteration (gn/bfgs/sr1)
      CharacterVector hsource_out(hsource.size());
      for (std::size_t i = 0; i < hsource.size(); ++i) hsource_out[i] = hsource[i];
      result["hessianSource"] = hsource_out;
    }
  }
};

// Number of consecutive rejected steps with a flat objective after which the run
// counts as stagnant. Five rejections reduce the radius by ~4^5; a still-flat
// objective is then below the resolution, typically the noise of the ODE solver.
const int kStallLimit = 5;

// A stall consists of rejected steps, so the iterate is unchanged and a new
// evaluation of the curvature returns the same matrix. A reseed requires a
// changed iterate; this limits the number of reseeds.
const int kReseedLimit = 8;

inline const char* subproblem_label(bool is_newton, bool is_hard, bool is_easy) {
  if (is_newton)          return "Newton";
  if (is_hard && is_easy) return "hard-easy";
  if (is_hard)            return "hard-hard";
  return "easy-easy";
}

// Derivative level requested by the kernel, each level including the preceding
// ones. The R closure translates it into `deriv`, `hessian` and `deriv2`,
// according to the formals of the objective.
enum Curvature { CV_VALUE = 0, CV_GRADIENT = 1, CV_GN = 2, CV_EXACT = 3 };

// Message of the last failed evaluation, for errors that terminate a run.
inline std::string& last_eval_error() {
  static std::string msg;
  return msg;
}

// Converts an R-level failure into eval_ok = false but propagates a user
// interrupt: catch(...) alone would count Ctrl-C as a failed evaluation.
inline bool eval_objfun(Function& objfun, const NumericVector& x, List& out,
                        int want = CV_GN) {
  try {
    RObject res = objfun(x, want);
    if (Rf_inherits(res, "try-error")) {
      last_eval_error() = Rf_length(res) ? CHAR(STRING_ELT(res, 0)) : "unknown error";
      return false;
    }
    out = as<List>(res);
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    last_eval_error() = e.what();
    return false;
  } catch (...) {
    last_eval_error() = "unknown error";
    return false;
  }
  return true;
}

// The same with the phase: `phase`, 0-based, selects the phase settings that the
// R closure applies to the evaluation.
inline bool eval_objfun(Function& objfun, const NumericVector& x, List& out,
                        int want, int phase) {
  try {
    RObject res = objfun(x, want, phase);
    if (Rf_inherits(res, "try-error")) {
      last_eval_error() = Rf_length(res) ? CHAR(STRING_ELT(res, 0)) : "unknown error";
      return false;
    }
    out = as<List>(res);
  } catch (Rcpp::internal::InterruptedException&) {
    throw;
  } catch (std::exception& e) {
    last_eval_error() = e.what();
    return false;
  } catch (...) {
    last_eval_error() = "unknown error";
    return false;
  }
  return true;
}

// The error raised if the objective fails at parinit.
[[noreturn]] inline void stop_parinit_failed() {
  stop("parinit not feasible: objfun failed: " + last_eval_error());
}

// An objective may omit the Hessian by returning NULL. Reads the raw SEXP, so
// that no exception is thrown outside the try block of eval_objfun, and copies
// column-major, the layout of H_full.
inline bool read_hessian(const List& out, int K, std::vector<double>& H) {
  if (!out.containsElementNamed("hessian")) return false;
  SEXP h = out["hessian"];
  if (TYPEOF(h) != REALSXP) return false;
  SEXP dim = Rf_getAttrib(h, R_DimSymbol);
  if (TYPEOF(dim) != INTSXP || Rf_length(dim) != 2) return false;
  if (INTEGER(dim)[0] != K || INTEGER(dim)[1] != K) return false;
  const double* p = REAL(h);
  H.assign(p, p + (std::size_t) K * K);
  return true;
}

}}  // namespace dmod::trust_driver

#endif  // DMOD_TRUST_DRIVER_H
