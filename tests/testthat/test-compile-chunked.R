## Past the shell's argument limit compile() links through a chunked static
## archive instead of naming every object on the SHLIB command line.


test_that("compile() links many conditions through a chunked archive", {

  withr::local_dir(tempdir())
  ## Force the archive route without generating a thousand sources.
  withr::local_options(dMod2.compile.cmdlimit = 1L)

  conditions <- sprintf("chk%02d", 1:4)
  p <- Reduce("+", lapply(conditions, function(cn)
    P(eqnvec(k1 = "exp(logk1)", A0 = "exp(logA0)*scale"),
      condition = cn, compile = FALSE, modelname = paste0("chunked_p_", cn))))

  expect_message(compile(p, output = "chunked_all", cores = 1), "archived 3 objects")

  expect_true(file.exists(paste0("chunked_all", .Platform$dynlib.ext)))

  ## Every condition's entry point resolves out of the single shared object.
  out <- p(c(logk1 = log(2), logA0 = log(3), scale = 5), deriv = TRUE)
  expect_equal(vapply(conditions, function(cn) unname(out[[cn]]["A0"]), 0),
               setNames(rep(15, length(conditions)), conditions))
  J <- attr(out[[conditions[length(conditions)]]], "deriv")
  expect_equal(J["A0", "scale"], 3)
  expect_equal(J["k1", "logk1"], 2)

})


test_that("compile() compiles the sources of an output in parallel", {

  withr::local_dir(tempdir())
  conditions <- sprintf("par%02d", 1:3)
  p <- Reduce("+", lapply(conditions, function(cn)
    P(eqnvec(k1 = "exp(logk1)", A0 = "exp(logA0)*scale"),
      condition = cn, compile = FALSE, modelname = paste0("parallel_p_", cn))))

  compile(p, output = "parallel_all", cores = 2)
  out <- p(c(logk1 = log(2), logA0 = log(3), scale = 5))
  expect_equal(vapply(conditions, function(cn) unname(out[[cn]]["A0"]), 0),
               setNames(rep(15, length(conditions)), conditions))

})


test_that("compile() builds one shared object per source in parallel with per-source flags", {

  dir <- withr::local_tempdir()
  # BLAS calls link only when PKG_LIBS reaches the link of each source
  objs <- lapply(1:3, function(i) {
    f <- file.path(dir, sprintf("par_blas%d.c", i))
    writeLines(c("#include <R_ext/BLAS.h>", sprintf("double par_blas%d(void) {", i),
                 "  double x[2] = {1, 2}; int n = 2, one = 1;",
                 "  return F77_CALL(ddot)(&n, x, &one, x, &one);", "}"), f)
    structure(list(), compileInfo = list(list(srcfile = f, compileArgs = "", linkArgs = "")))
  })
  suppressMessages(do.call(compile, c(objs, list(cores = 2))))
  expect_true(all(is.loaded(sprintf("par_blas%d", 1:3))))

})


test_that("a source that fails to compile in parallel is an error naming it", {

  dir <- withr::local_tempdir()
  src <- function(name, body) {
    f <- file.path(dir, paste0(name, ".c"))
    writeLines(body, f)
    structure(list(), compileInfo = list(list(srcfile = f, compileArgs = "",
                                              linkArgs = "")))
  }
  good <- src("fail_good", "int fail_good(void) { return 1; }")
  bad  <- src("fail_bad", "int fail_bad(void) { return fail_undeclared; }")

  for (out in list(NULL, "fail_out")) {
    warned <- FALSE
    expect_error(
      withCallingHandlers(
        suppressMessages(compile(good, bad, output = out, cores = 2)),
        warning = function(w) {
          warned <<- TRUE
          invokeRestart("muffleWarning")
        }),
      "fail_bad\\.c")
    expect_false(warned)
  }

})


test_that("compile() refuses more shared objects than R can load", {

  withr::local_dir(tempdir())
  withr::local_envvar(R_MAX_NUM_DLLS = "1")

  p <- P(eqnvec(k1 = "exp(logk1)"), condition = "dll",
         compile = FALSE, modelname = "chunked_budget")

  expect_error(compile(p), "R_MAX_NUM_DLLS")

})


test_that("compile() reuses objects whose source and command are unchanged", {

  withr::local_dir(withr::local_tempdir())

  trafo <- eqnvec(k1 = "exp(logk1)", A0 = "exp(logA0)*scale")
  conditions <- sprintf("reuse%02d", 1:9)
  mk <- function() Reduce("+", lapply(conditions, function(cn)
    P(trafo, condition = cn, compile = FALSE, modelname = paste0("reuse_p_", cn))))

  ## The index keys on source bytes and compile command, so the shared object
  ## may take a fresh name each time and the objects are still reused.
  # expect_no_match() forces the argument twice, so compile runs once into a variable.
  p <- mk()
  out1 <- capture.output(compile(p, output = "reuse_all_1", cores = 1), type = "message")
  expect_no_match(out1, "reusing")

  ## Codegen rewrites every source, so only the content decides.
  p <- mk()
  expect_message(compile(p, output = "reuse_all_2", cores = 1),
                paste("reusing", length(conditions), "unchanged"))
  out <- p(c(logk1 = log(2), logA0 = log(3), scale = 5), deriv = TRUE)
  expect_equal(as.numeric(out[[conditions[1]]]["A0"]), 15)
  expect_equal(attr(out[[conditions[9]]], "deriv")["k1", "logk1"], 2)

  ## A changed compile command has to invalidate the entry.
  out3 <- capture.output(compile(p, output = "reuse_all_3", cores = 1,
                                 args = "-DDMOD_TEST_FLAG"), type = "message")
  expect_no_match(out3, "reusing")

})


test_that(".compilePCHIncludes only accepts prologues it can safely prepend", {

  d <- withr::local_tempdir()
  clean <- file.path(d, "clean.cpp")
  writeLines(c("/** generated **/", "", "#include <cmath>", "#include <vector>",
               "double f() { return 0; }"), clean)
  expect_equal(dMod2:::.compilePCHIncludes(clean), c("#include <cmath>", "#include <vector>"))

  ## A macro ahead of the includes can change how they expand, so no header.
  guarded <- file.path(d, "guarded.cpp")
  writeLines(c("#define _USE_MATH_DEFINES", "#include <cmath>", "double f() { return 0; }"),
             guarded)
  expect_null(dMod2:::.compilePCHIncludes(c(clean, guarded)))
  expect_null(dMod2:::.compilePCHIncludes(file.path(d, "none.cpp") |>
                                    (\(f) { writeLines("int f();", f); f })()))

})


skip_if_no_compile <- function() {
  testthat::skip_if_not_installed("cppDE")
  testthat::skip_on_cran()
}


## `...` holds the objects, so a misspelled argument name would be taken for
## one and dropped without a word.

test_that("compile rejects a named argument that has no sources", {
  fake <- structure(list(), class = c("obsfn", "fn"))

  expect_error(compile(fake, outout = "all"), "did you mean `output`")
  expect_error(compile(fake, coress = 2), "did you mean `cores`")
  expect_error(compile(fake, wumpus = 1), "`wumpus`")
  # naming the objects themselves is not what the check is after
  expect_false(grepl("did you mean",
                     tryCatch({ compile(myfn = fake); "" },
                              error = function(e) conditionMessage(e))))
})


test_that("output places the shared object where it says", {
  skip_if_no_compile()
  bench <- fx_decay_compiled()
  so <- .Platform$dynlib.ext
  d <- file.path(tempdir(), paste0("cmp_", as.integer(runif(1, 1e6, 9e6))))
  dir.create(d)

  # a name with a directory is taken as given
  invisible(capture.output(
    compile(bench$gfn, bench$xfn, output = file.path(d, "combined"), cores = 1)))
  expect_true(file.exists(file.path(d, paste0("combined", so))))

  # a bare name lands next to the sources
  src <- attr(bench$xfn, "compileInfo")[[1]]$srcfile
  suppressMessages(compile(bench$gfn, bench$xfn, output = "bare", cores = 1))
  expect_true(file.exists(file.path(dirname(src), paste0("bare", so))))

})

test_that("compile() restores the environment and writes no symbol table", {
  skip_if_no_compile()
  bench <- fx_decay_compiled()
  d <- file.path(tempdir(), paste0("cmp_env_", as.integer(runif(1, 1e6, 9e6))))
  dir.create(d)
  withr::local_dir(d)
  withr::local_envvar(PKG_CFLAGS = "-DDMOD_PRESET",
                      `_R_SHLIB_BUILD_OBJECTS_SYMBOL_TABLES_` = "TRUE")

  suppressMessages(compile(bench$gfn, bench$xfn, output = file.path(d, "env"), cores = 1))
  expect_identical(Sys.getenv("PKG_CFLAGS"), "-DDMOD_PRESET")
  expect_identical(Sys.getenv("_R_SHLIB_BUILD_OBJECTS_SYMBOL_TABLES_"), "TRUE")
})
