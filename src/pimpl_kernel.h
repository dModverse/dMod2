// The steady states of Pimpl() in C++: the roots of the Pimpl system by the pseudo-transient continuation
// of cppDE, started from the last root of the same condition and start values and from the start given by
// the parameters, with the derivatives by the implicit function theorem.

#ifndef DMOD2_PIMPL_KERNEL_H
#define DMOD2_PIMPL_KERNEL_H

#include <Rinternals.h>

#include <string>
#include <vector>

namespace dmod {
namespace pimpl {

struct State;

// x exp(C' lambda) on C x = total for the n positive states xa; C is k x n, column-major.
void onManifold(double* xa, int n, const double* C, int k, const double* total);

// The steady state of `st` at the parameters `pv` from the start `guess` (the dependent states),
// with derivatives of order `order`.
struct Request {
  State* st = nullptr;
  std::vector<double> pv, guess;
  int order = 0;
  std::string key;  // the condition; the last root for the same condition and guess is the first start
};

// The root x [ndep], D [ndep, npar] and D2 [ndep, npar, npar], if requested by the order and available
// from the implicit function theorem.
struct Root {
  std::vector<double> x, D, D2;
  bool hasD = false, hasD2 = false;
};

// Computes the roots of `req` in `threads` threads, repeated values from memory; the result is independent
// of the number of threads. Returns false with `error` if a root is not found; `warnings` collects the
// warnings to be reported by R.
bool roots(const std::vector<Request>& req, std::vector<Root>& out, int threads, std::string& error,
           std::vector<std::string>& warnings);

// The state behind an external pointer of pimpl_state(), nullptr if it no longer exists.
State* stateOf(SEXP xp);

}  // namespace pimpl
}  // namespace dmod

#endif
