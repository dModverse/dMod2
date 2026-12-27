// Returns heap memory freed by the process to the system, if supported by the C library.

#include <Rcpp.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

// [[Rcpp::export]]
void release_heap() {
#ifdef __GLIBC__
  malloc_trim(0);
#endif
}
