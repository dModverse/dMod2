#' Package initialization
#'
#' Declares the Python packages of the SBML, PEtab and symbolic layers with
#' `reticulate::py_require()` when reticulate loads, without starting Python.
#' symident is required on first use by `.symident()`.
#'
#' @keywords internal
#' @importFrom stats setNames predict density median dnorm
#' @importFrom utils globalVariables
#' @noRd
.onLoad <- function(libname, pkgname) {
  declare <- function(...) reticulate::py_require(c("python-libsbml", "sympy", "scipy", "numpy"))
  if (isNamespaceLoaded("reticulate")) declare()
  else setHook(packageEvent("reticulate", "onLoad"), declare)
}

# Guard for optionally-Suggested feature dependencies: fail with an actionable
# message if the package a feature needs is not installed. Lets heavy/optional
# deps (Python bridge, SBML/PEtab I/O, LP solver) live in Suggests, not Imports.
.require_ns <- function(pkg, feature) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is required for ", feature,
         "; install it with install.packages(\"", pkg, "\").", call. = FALSE)
  invisible(TRUE)
}

# cppDE's install-time SUNDIALS/KLU flags, read from the (unexported)
# cvodeConfig environment. All-empty when unavailable.
.cppDE_config <- function() {
  empty <- list(available = FALSE, cflags = "", libs = "",
                klu_available = FALSE, klu_cflags = "", klu_libs = "")
  if (!requireNamespace("cppDE", quietly = TRUE)) return(empty)
  cfg <- get0("cvodeConfig", envir = asNamespace("cppDE"), inherits = FALSE)
  if (!is.environment(cfg)) return(empty)
  utils::modifyList(empty, as.list(cfg)[names(empty)][
    !vapply(as.list(cfg)[names(empty)], is.null, logical(1))])
}
