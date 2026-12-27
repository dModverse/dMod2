// dMod normL2 C++ kernel.
//
// Inputs: a prdlist (one prdframe per condition), the errmodel output per condition,
// and a precomputed metadata table mapping data rows to prediction/errmodel cells. For
// each condition (optionally OpenMP-parallel, `threads > 1`), the rows are partitioned
// into ALOQ and BLOQ, the contributions computed by accumulate_aloq / accumulate_bloq
// from residual_kernel, and the gradient/Hessian over the condition-local parameters
// added to a global gradient/Hessian indexed by `par_names_global`.
//
// Parallel safety: all R API access (extracting matrices, attributes, ints)
// happens in the serial phase 1 (gather). Phase 2 (accumulate) only touches
// plain std::vector data; every condition has a separate slot, merged serially
// after the parallel region.

#include "residual_kernel.h"
#include <cppde/cppde_blas_threads.hpp>

#include <Rcpp.h>
#include <vector>
#include <string>
#include <unordered_map>
#include <cstddef>
#include <cstring>
#include <stdexcept>

// Set in the child of a fork: the OpenMP thread pool of the parent does not exist there,
// so a parallel region with more than one thread would not terminate.
#if !defined(_WIN32)
#include <pthread.h>
namespace {
bool normL2Forked = false;
struct NormL2ForkGuard {
  NormL2ForkGuard() { pthread_atfork(nullptr, nullptr, [] { normL2Forked = true; }); }
} normL2ForkGuard;
}
static inline bool dmod_normL2_forked() { return normL2Forked; }
#else
static inline bool dmod_normL2_forked() { return false; }
#endif

#ifdef _OPENMP
#  include <omp.h>
#endif

using namespace Rcpp;

namespace {

// Per-condition packed data, built outside the OpenMP region.
struct CondInputs {
  int n_data        = 0;
  int n_aloq        = 0;
  int n_bloq        = 0;
  int n_par_local   = 0;
  bool has_dsigma   = false;
  bool has_d2pred   = false;
  bool has_d2sigma  = false;
  // local par -> global par index (1-based; 0 means not in global, skipped)
  std::vector<int> par_idx_global;
  // ALOQ-first ordering for all arrays; the first n_aloq entries are ALOQ rows,
  // followed by n_bloq BLOQ rows. n_data == n_aloq + n_bloq.
  std::vector<double> pred;
  std::vector<double> y_data;
  std::vector<double> sigma;
  std::vector<double> lloq;
  std::vector<double> dpred;    // row-major [n_data, n_par_local]
  std::vector<double> dsigma;   // row-major [n_data, n_par_local], or empty
  std::vector<double> d2pred;   // row-major [n_data, n_par_local^2], or empty
  std::vector<double> d2sigma;  // row-major [n_data, n_par_local^2], or empty
};


inline int match_name(const CharacterVector& haystack, const std::string& s) {
  for (int i = 0; i < haystack.size(); ++i) {
    if (as<std::string>(haystack[i]) == s) return i;  // 0-based
  }
  return -1;
}

// Parameter axis of a deriv array. R drops zero-length dimnames, so the entry is NULL for
// an array over no parameters.
inline CharacterVector par_axis_names(const NumericVector& d) {
  List dn = d.attr("dimnames");
  if (dn.size() < 3 || Rf_isNull(dn[2])) return CharacterVector(0);
  return dn[2];
}

CondInputs gather_one_condition(
    NumericMatrix prdf,
    Nullable<NumericMatrix> err_mat_opt,
    const List& meta,
    const std::unordered_map<std::string, int>& global_index,
    bool want_d2pred) {
  CondInputs C;
  IntegerVector t_idx       = meta["t_idx_in_pred"];        // 1-based
  IntegerVector o_idx       = meta["o_idx_in_pred"];
  IntegerVector o_idx_d     = meta["o_idx_in_deriv"];
  IntegerVector bloq_mask   = meta["bloq_mask"];             // 0/1 per data row
  IntegerVector t_idx_err   = meta["t_idx_in_err"];
  IntegerVector o_idx_err   = meta["o_idx_in_err"];
  IntegerVector o_idx_err_d = meta["o_idx_in_err_deriv"];
  IntegerVector sigma_is_na = meta["sigma_is_na"];           // 0/1 per data row
  NumericVector y_in        = meta["y_data"];                // already LOQ-substituted
  NumericVector lloq_in     = meta["lloq"];
  NumericVector sigma_fixed = meta["sigma_fixed"];           // per-row, 0 where errmodel supplies

  const int n_data = t_idx.size();
  C.n_data = n_data;

  // Determines par_local from the deriv dimnames of the prdframe. A value-only evaluation
  // (deriv = FALSE) has no deriv attribute; n_par_local is then 0 and all derivative
  // gathers below are skipped.
  RObject deriv_attr_sexp = prdf.attr("deriv");
  const bool has_deriv = !deriv_attr_sexp.isNULL();
  NumericVector dpred_flat;
  CharacterVector par_local_names;
  int Dp0 = 0, Dp1 = 0, n_par_local = 0;
  if (has_deriv) {
    dpred_flat = NumericVector(deriv_attr_sexp);
    IntegerVector deriv_dim = dpred_flat.attr("dim");
    par_local_names = par_axis_names(dpred_flat);
    Dp0 = deriv_dim[0];
    Dp1 = deriv_dim[1];
    n_par_local = par_local_names.size();
  }
  // Parameters that only affect the error model extend the local axis; their dpred is
  // zero.
  const int n_pred_par = n_par_local;
  if (has_deriv && err_mat_opt.isNotNull()) {
    RObject ed0 = NumericMatrix(err_mat_opt.get()).attr("deriv");
    if (!ed0.isNULL()) {
      const CharacterVector en = par_axis_names(NumericVector(ed0));
      for (int q = 0; q < en.size(); ++q)
        if (match_name(par_local_names, as<std::string>(en[q])) < 0) par_local_names.push_back(en[q]);
      n_par_local = par_local_names.size();
    }
  }
  C.n_par_local = n_par_local;

  C.par_idx_global.resize(n_par_local);
  for (int p = 0; p < n_par_local; ++p) {
    const auto hit = global_index.find(as<std::string>(par_local_names[p]));
    C.par_idx_global[p] = (hit == global_index.end()) ? 0 : (hit->second + 1);  // 1-based
  }

  // ALOQ-first permutation: stable sort indices so ALOQ rows come first.
  std::vector<int> perm(n_data);
  int aw = 0, bw = 0;
  for (int i = 0; i < n_data; ++i) {
    if (bloq_mask[i] == 0) ++aw; else ++bw;
  }
  C.n_aloq = aw;
  C.n_bloq = bw;
  int a_pos = 0, b_pos = C.n_aloq;
  for (int i = 0; i < n_data; ++i) {
    perm[bloq_mask[i] == 0 ? a_pos++ : b_pos++] = i;
  }

  // a truncated solve has fewer rows than the index
  for (int i = 0; i < n_data; ++i) {
    if (t_idx[i] < 1 || t_idx[i] > prdf.nrow() || o_idx[i] < 1 || o_idx[i] > prdf.ncol() ||
        (n_par_local > 0 && (t_idx[i] > Dp0 || o_idx_d[i] < 1 || o_idx_d[i] > Dp1)))
      throw std::runtime_error("normL2_kernel: data point outside the prediction "
                               "(an incomplete solve?).");
    if (sigma_is_na[i] && !err_mat_opt.isNull()) {
      NumericMatrix em(err_mat_opt.get());
      if (t_idx_err[i] < 1 || t_idx_err[i] > em.nrow() ||
          o_idx_err[i] < 1 || o_idx_err[i] > em.ncol())
        throw std::runtime_error("normL2_kernel: data point outside the error model.");
    }
  }

  // Gather scalar arrays.
  C.pred.resize(n_data);
  C.y_data.resize(n_data);
  C.sigma.resize(n_data);
  C.lloq.resize(n_data);
  for (int j = 0; j < n_data; ++j) {
    const int i = perm[j];
    const int ti = t_idx[i] - 1;
    const int oi = o_idx[i] - 1;
    C.pred[j]   = prdf(ti, oi);
    C.y_data[j] = y_in[i];
    C.lloq[j]   = lloq_in[i];
    if (sigma_is_na[i]) {
      if (err_mat_opt.isNull())
        throw std::runtime_error("normL2_kernel: NA sigma but no errmodel for this condition.");
      NumericMatrix em(err_mat_opt.get());
      const int tei = t_idx_err[i] - 1;
      const int oei = o_idx_err[i] - 1;
      C.sigma[j] = em(tei, oei);
    } else {
      C.sigma[j] = sigma_fixed[i];
    }
  }

  // Gather dpred (skipped entirely for value-only conditions).
  if (n_par_local > 0) {
    C.dpred.assign((std::size_t) n_data * n_par_local, 0.0);
    for (int j = 0; j < n_data; ++j) {
      const int i = perm[j];
      const int ti = t_idx[i] - 1;
      const int od = o_idx_d[i] - 1;
      double* row = C.dpred.data() + (std::size_t) j * n_par_local;
      for (int p = 0; p < n_pred_par; ++p) {
        row[p] = dpred_flat[ti + od * Dp0 + p * Dp0 * Dp1];
      }
    }
  }

  // Gather d2pred if requested + present.
  if (want_d2pred) {
    RObject d2_sexp = prdf.attr("deriv2");
    if (!d2_sexp.isNULL()) {
      NumericVector d2_attr(d2_sexp);
      IntegerVector d2_dim = d2_attr.attr("dim");
      if (d2_dim.size() == 4) {
        const int D0 = d2_dim[0], D1 = d2_dim[1], D2 = d2_dim[2];
        if (n_pred_par > 0 && (D0 != Dp0 || D1 != Dp1 || D2 != n_pred_par || d2_dim[3] != n_pred_par))
          throw std::runtime_error("normL2_kernel: deriv2 of the prediction does not match deriv.");
        const std::size_t N2 = (std::size_t) n_par_local * (std::size_t) n_par_local;
        C.d2pred.assign((std::size_t) n_data * N2, 0.0);
        // col-major [time, obs, par1, par2]; dimnames 3 and 4 are the parameters of deriv
        for (int j = 0; j < n_data; ++j) {
          const int i = perm[j];
          const int ti = t_idx[i] - 1;
          const int od = o_idx_d[i] - 1;
          double* dst = C.d2pred.data() + (std::size_t) j * N2;
          for (int p = 0; p < n_pred_par; ++p) {
            for (int q = 0; q < n_pred_par; ++q) {
              dst[(std::size_t) p * n_par_local + q] =
                  d2_attr[ti + od * D0 + p * D0 * D1 + q * D0 * D1 * D2];
            }
          }
        }
        C.has_d2pred = true;
      }
    }
  }

  // Gather dsigma / d2sigma if errmodel has deriv (mapped from err-par names
  // to local pars). Skipped for value-only conditions (no local pars).
  if (err_mat_opt.isNotNull() && n_par_local > 0) {
    NumericMatrix em(err_mat_opt.get());
    RObject ed_sexp = em.attr("deriv");
    if (!ed_sexp.isNULL()) {
      NumericVector ed_attr(ed_sexp);
      IntegerVector ed_dim = ed_attr.attr("dim");
      if (ed_dim.size() < 2)
        throw std::runtime_error("normL2_kernel: deriv of the error model has no dimensions.");
      const int Ed0 = ed_dim[0];
      const int Ed1 = ed_dim[1];
      CharacterVector err_par_names = par_axis_names(ed_attr);
      const int n_err_par = err_par_names.size();
      if ((R_xlen_t) Ed0 * Ed1 * n_err_par > ed_attr.size())
        throw std::runtime_error("normL2_kernel: deriv of the error model is shorter than the dimensions.");
      for (int i = 0; i < n_data; ++i)
        if (sigma_is_na[i] && (t_idx_err[i] > Ed0 || o_idx_err_d[i] > Ed1))
          throw std::runtime_error("normL2_kernel: data point outside the error model derivatives.");
      std::vector<int> err_to_local(n_err_par, -1);
      for (int q = 0; q < n_err_par; ++q) {
        std::string nm = as<std::string>(err_par_names[q]);
        for (int p = 0; p < n_par_local; ++p) {
          if (as<std::string>(par_local_names[p]) == nm) {
            err_to_local[q] = p; break;
          }
        }
      }
      C.dsigma.assign((std::size_t) n_data * n_par_local, 0.0);
      bool any = false;
      for (int j = 0; j < n_data; ++j) {
        const int i = perm[j];
        if (!sigma_is_na[i]) continue;  // fixed sigma row: no dsigma
        const int tei = t_idx_err[i] - 1;
        const int oed_one = o_idx_err_d[i];
        if (oed_one <= 0) continue;
        const int oed = oed_one - 1;
        double* row = C.dsigma.data() + (std::size_t) j * n_par_local;
        for (int q = 0; q < n_err_par; ++q) {
          const int lp = err_to_local[q];
          if (lp < 0) continue;
          row[lp] = ed_attr[tei + oed * Ed0 + q * Ed0 * Ed1];
          any = true;
        }
      }
      C.has_dsigma = any;

      // d2sigma: same err-par -> local-par mapping; gathered only if deriv2 is requested
      // (= want_d2pred) and the errmodel provides it.
      if (want_d2pred) {
        RObject ed2_sexp = em.attr("deriv2");
        if (!ed2_sexp.isNULL()) {
          NumericVector ed2_attr(ed2_sexp);
          IntegerVector ed2_dim = ed2_attr.attr("dim");
          if (ed2_dim.size() == 4) {
            const int E0 = ed2_dim[0], E1 = ed2_dim[1], E2 = ed2_dim[2];
            if (n_err_par > 0 && (E0 != Ed0 || E1 != Ed1 || E2 != n_err_par || ed2_dim[3] != n_err_par))
              throw std::runtime_error("normL2_kernel: deriv2 of the error model does not match deriv.");
            // dimnames 3 and 4 are err_par_names, so the err_to_local mapping above applies
            const std::size_t N2 = (std::size_t) n_par_local
                                   * (std::size_t) n_par_local;
            C.d2sigma.assign((std::size_t) n_data * N2, 0.0);
            bool any2 = false;
            for (int j = 0; j < n_data; ++j) {
              const int i = perm[j];
              if (!sigma_is_na[i]) continue;
              const int tei = t_idx_err[i] - 1;
              const int oed_one = o_idx_err_d[i];
              if (oed_one <= 0) continue;
              const int oed = oed_one - 1;
              double* dst = C.d2sigma.data() + (std::size_t) j * N2;
              for (int p = 0; p < n_err_par; ++p) {
                const int lp = err_to_local[p];
                if (lp < 0) continue;
                for (int q = 0; q < n_err_par; ++q) {
                  const int lq = err_to_local[q];
                  if (lq < 0) continue;
                  const double v = ed2_attr[tei + oed * E0
                                            + p * E0 * E1
                                            + q * E0 * E1 * E2];
                  dst[(std::size_t) lp * n_par_local + lq] = v;
                  if (v != 0.0) any2 = true;
                }
              }
            }
            C.has_d2sigma = any2;
          }
        }
      }
    }
  }

  return C;
}

}  // namespace


namespace {

dmod::BloqMode parse_normL2_bloq_mode(const std::string& s) {
  if (s == "M1")     return dmod::BloqMode::M1;
  if (s == "M3")     return dmod::BloqMode::M3;
  if (s == "M4NM")   return dmod::BloqMode::M4NM;
  if (s == "M4BEAL") return dmod::BloqMode::M4BEAL;
  if (s == "NONE")   return dmod::BloqMode::NONE;
  throw std::runtime_error("normL2_kernel: unknown bloq_mode '" + s +
                           "' (expected one of M1, M3, M4NM, M4BEAL).");
}

}  // namespace


// [[Rcpp::export]]
List normL2_kernel(
    List prediction,
    Nullable<List> err_list_opt,
    List meta_list,
    CharacterVector par_names_global,
    bool deriv2_requested,
    int threads,
    std::string bloq_mode = "M3",
    bool build_hessian = true,
    bool want_seed = false,
    bool local_blocks = false,
    double t_df = 0,
    bool expected = false,
    bool want_rows = false) {

  const int n_cond = prediction.size();
  if ((int) meta_list.size() != n_cond)
    throw std::runtime_error("normL2_kernel: meta_list size mismatch.");
  const int n_par_global = par_names_global.size();

  const dmod::BloqMode bmode = parse_normL2_bloq_mode(bloq_mode);

  List err_list;
  if (err_list_opt.isNotNull()) err_list = err_list_opt.get();

  // Phase 1: gather (serial, R API allowed). The global names are hashed once, and the
  // local parameters of the conditions are matched against the hash table.
  std::unordered_map<std::string, int> global_index;
  global_index.reserve(n_par_global);
  for (int g = n_par_global - 1; g >= 0; --g) global_index[as<std::string>(par_names_global[g])] = g;
  std::vector<CondInputs> conds;
  conds.reserve(n_cond);
  for (int c = 0; c < n_cond; ++c) {
    NumericMatrix prdf = as<NumericMatrix>(prediction[c]);
    Nullable<NumericMatrix> err_opt = R_NilValue;
    if (err_list_opt.isNotNull()) {
      SEXP em_sexp = err_list[c];
      if (em_sexp != R_NilValue) {
        err_opt = Nullable<NumericMatrix>(NumericMatrix(em_sexp));
      }
    }
    conds.push_back(gather_one_condition(
        prdf, err_opt, as<List>(meta_list[c]),
        global_index, deriv2_requested));
  }

  // Phase 2: accumulate (parallel-over-conditions)
  std::vector<double> grad_global(n_par_global, 0.0);
  std::vector<double> hess_global;
  // With local_blocks the caller assembles a separate matrix from the blocks of the
  // conditions, as in the condensing step of multiple shooting, and does not use a global
  // one of n_par_global^2.
  const bool build_global_hessian = build_hessian && !local_blocks;
  if (build_global_hessian)
    hess_global.assign((std::size_t) n_par_global * n_par_global, 0.0);
  double value_global = 0.0;
  double chi2_global  = 0.0;

  int n_threads = std::max(1, threads);
#ifndef _OPENMP
  n_threads = 1;
#else
  n_threads = std::min(n_threads, omp_get_num_procs());
#endif
  // a forked child has none of the OpenMP threads of the parent
  if (dmod_normL2_forked()) n_threads = 1;
  // the requested team size, at most the number of processors, also for fewer conditions,
  // so that OpenMP retains the threads
  if (n_cond <= 1) n_threads = 1;
  cppde::detail::serial_blas_scope blas(n_threads > 1);

  dmod::AccumOpts base_opts;
  base_opts.use_deriv2_exact = deriv2_requested;
  base_opts.bloq_mode        = bmode;
  // Student-t with t_df degrees of freedom; 0 or infinite is the normal likelihood
  if (t_df > 0) base_opts.t_df = t_df;
  base_opts.build_hessian    = build_hessian;
  base_opts.expected_information = expected;

  // One slot per condition in the condition-local parameter space, allocated here so that
  // the threads neither allocate nor share memory; merged serially after the region.
  std::vector<double> value_c(n_cond, 0.0);
  std::vector<double> chi2_c(n_cond, 0.0);
  std::vector<std::vector<double> > grad_c(n_cond), hess_c(n_cond);
  // The reverse seeds, one pair per condition, in the row order of the meta table: ALOQ
  // rows first, then BLOQ. The caller maps them back to times and observables.
  std::vector<std::vector<double> > seedp_c(n_cond), seeds_c(n_cond), chip_c(n_cond), chis_c(n_cond);
  const bool seeds_on = want_seed || want_rows;
  for (int c = 0; c < n_cond; ++c) {
    const int npl = conds[c].n_par_local;
    grad_c[c].assign(npl, 0.0);
    if (build_hessian) hess_c[c].assign((std::size_t) npl * npl, 0.0);
    if (seeds_on) {
      const int nrow = conds[c].n_aloq + conds[c].n_bloq;
      seedp_c[c].assign(nrow, 0.0);
      seeds_c[c].assign(nrow, 0.0);
      chip_c[c].assign(nrow, 0.0);
      chis_c[c].assign(nrow, 0.0);
    }
  }

#ifdef _OPENMP
  #pragma omp parallel num_threads(n_threads)
#endif
  {
#ifdef _OPENMP
    #pragma omp for schedule(static)
#endif
    for (int c = 0; c < n_cond; ++c) {
      const CondInputs& C = conds[c];
      const int npl = C.n_par_local;

      double* grad_cond = grad_c[c].data();
      double* hess_cond = build_hessian ? hess_c[c].data() : nullptr;
      double  value_cond = 0.0;
      double  chi2_cond  = 0.0;

      dmod::AccumOpts opts = base_opts;
      opts.sigma_depends_on_par = C.has_dsigma;
      opts.d2sigma_present      = C.has_d2sigma;

      // ALOQ rows
      if (C.n_aloq > 0) {
        dmod::accumulate_aloq_residual(
            C.n_aloq, npl,
            C.pred.data(), C.dpred.data(),
            C.has_d2pred ? C.d2pred.data() : nullptr,
            C.y_data.data(), C.sigma.data(),
            C.has_dsigma  ? C.dsigma.data()  : nullptr,
            C.has_d2sigma ? C.d2sigma.data() : nullptr,
            C.lloq.data(),
            opts,
            value_cond, chi2_cond, grad_cond, hess_cond,
            seeds_on ? seedp_c[c].data() : nullptr,
            seeds_on ? seeds_c[c].data() : nullptr);
        if (want_seed)
          dmod::chi2_seeds(C.n_aloq, C.pred.data(), C.y_data.data(), C.sigma.data(),
                           chip_c[c].data(), chis_c[c].data());
      }
      // BLOQ rows (offset = n_aloq)
      if (C.n_bloq > 0) {
        const std::size_t off_n  = (std::size_t) C.n_aloq;
        const std::size_t off_n2 = off_n * npl;
        const std::size_t off_n3 = off_n * (std::size_t) npl * (std::size_t) npl;
        dmod::accumulate_bloq_residual(
            C.n_bloq, npl,
            C.pred.data()   + off_n,
            C.dpred.data()  + off_n2,
            C.has_d2pred ? (C.d2pred.data() + off_n3) : nullptr,
            C.y_data.data() + off_n,
            C.sigma.data()  + off_n,
            C.has_dsigma  ? (C.dsigma.data()  + off_n2) : nullptr,
            C.has_d2sigma ? (C.d2sigma.data() + off_n3) : nullptr,
            C.lloq.data()   + off_n,
            opts,
            value_cond, grad_cond, hess_cond,
            seeds_on ? (seedp_c[c].data() + off_n) : nullptr,
            seeds_on ? (seeds_c[c].data() + off_n) : nullptr);
      }

      value_c[c] = value_cond;
      chi2_c[c]  = chi2_cond;
    }
  }

  // Scatter local -> global serially in condition order, so the result does
  // not depend on the thread count.
  for (int c = 0; c < n_cond; ++c) {
    const CondInputs& C = conds[c];
    const int npl = C.n_par_local;
    value_global += value_c[c];
    chi2_global  += chi2_c[c];
    for (int p = 0; p < npl; ++p) {
      const int g = C.par_idx_global[p] - 1;
      if (g < 0) continue;
      grad_global[g] += grad_c[c][p];
    }
    if (build_global_hessian)
    for (int p2 = 0; p2 < npl; ++p2) {
      const int g2 = C.par_idx_global[p2] - 1;
      if (g2 < 0) continue;
      for (int p1 = 0; p1 < npl; ++p1) {
        const int g1 = C.par_idx_global[p1] - 1;
        if (g1 < 0) continue;
        hess_global[(std::size_t) g1 + (std::size_t) g2 * n_par_global] +=
            hess_c[c][(std::size_t) p1 + (std::size_t) p2 * npl];
      }
    }
  }

  // Result as an objlist-shaped list. A value-only evaluation has n_par_global == 0; the
  // name/dimname assignment and the [0,0] write into the empty gradient/Hessian are then
  // skipped.
  NumericVector grad_R(grad_global.begin(), grad_global.end());
  if (n_par_global > 0) grad_R.names() = par_names_global;

  // Skipped under build_hessian = false: no matrix is allocated and the result has a NULL
  // hessian, not a zero placeholder.
  RObject hess_R = R_NilValue;
  if (build_global_hessian) {
    NumericMatrix H(n_par_global, n_par_global);
    if (n_par_global > 0) {
      std::memcpy(&H(0, 0), hess_global.data(),
                  sizeof(double) * (std::size_t) n_par_global * n_par_global);
      H.attr("dimnames") = List::create(par_names_global, par_names_global);
    }
    hess_R = H;
  }

  RObject seed_R = R_NilValue;
  if (want_seed) {
    List sp(n_cond), ss(n_cond), cp(n_cond), cs(n_cond);
    for (int c = 0; c < n_cond; ++c) {
      sp[c] = NumericVector(seedp_c[c].begin(), seedp_c[c].end());
      ss[c] = NumericVector(seeds_c[c].begin(), seeds_c[c].end());
      cp[c] = NumericVector(chip_c[c].begin(), chip_c[c].end());
      cs[c] = NumericVector(chis_c[c].begin(), chis_c[c].end());
    }
    seed_R = List::create(Named("pred") = sp, Named("sigma") = ss, Named("chi2_pred") = cp,
                          Named("chi2_sigma") = cs);
  }

  // The data rows of all conditions, stacked in condition order: the rows of the
  // predictions, followed by those of the sigmas that depend on parameters, with the
  // derivatives of the value with respect to them.
  RObject rows_R = R_NilValue;
  if (want_rows) {
    int n_rows = 0;
    for (int c = 0; c < n_cond; ++c)
      n_rows += conds[c].n_par_local > 0 ? conds[c].n_data * (conds[c].has_dsigma ? 2 : 1) : 0;
    NumericMatrix J(n_rows, n_par_global);
    NumericVector u(n_rows);
    int r0 = 0;
    for (int c = 0; c < n_cond; ++c) {
      const CondInputs& C = conds[c];
      const int npl = C.n_par_local;
      if (npl == 0) continue;
      const int nb = C.has_dsigma ? 2 : 1;
      for (int b = 0; b < nb; ++b) {
        const std::vector<double>& D = b == 0 ? C.dpred : C.dsigma;
        const std::vector<double>& U = b == 0 ? seedp_c[c] : seeds_c[c];
        for (int j = 0; j < C.n_data; ++j) {
          u[r0 + j] = U[j];
          for (int p = 0; p < npl; ++p) {
            const int g = C.par_idx_global[p] - 1;
            if (g >= 0) J(r0 + j, g) = D[(std::size_t) j * npl + p];
          }
        }
        r0 += C.n_data;
      }
    }
    rows_R = List::create(Named("jacobian") = J, Named("seeds") = u);
  }

  // Each condition in the condition parameter space, named after the columns of the
  // sensitivity block.
  RObject local_R = R_NilValue;
  if (local_blocks) {
    List loc(n_cond);
    for (int c = 0; c < n_cond; ++c) {
      const CondInputs& C = conds[c];
      const int npl = C.n_par_local;
      CharacterVector nm(npl);
      for (int p = 0; p < npl; ++p) {
        const int g = C.par_idx_global[p] - 1;
        nm[p] = (g < 0) ? String("") : String(par_names_global[g]);
      }
      NumericVector gl(grad_c[c].begin(), grad_c[c].end());
      if (npl > 0) gl.names() = nm;
      RObject hl = R_NilValue;
      if (build_hessian) {
        NumericMatrix H(npl, npl);
        if (npl > 0) {
          std::memcpy(&H(0, 0), hess_c[c].data(),
                      sizeof(double) * (std::size_t) npl * npl);
          H.attr("dimnames") = List::create(nm, nm);
        }
        hl = H;
      }
      loc[c] = List::create(Named("value")    = value_c[c],
                            Named("chi2")     = chi2_c[c],
                            Named("gradient") = gl,
                            Named("hessian")  = hl);
    }
    local_R = loc;
  }

  return List::create(
      Named("value")    = value_global,
      Named("chi2")     = chi2_global,
      Named("gradient") = grad_R,
      Named("hessian")  = hess_R,
      Named("seed")     = seed_R,
      Named("local")    = local_R,
      Named("rows")     = rows_R);
}
