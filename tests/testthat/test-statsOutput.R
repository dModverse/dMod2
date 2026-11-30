# Observable behavior of mstrust(), reduceReplicates(), fitErrorModel() and
# the result parsing of steadyStates(): saved fits, routing, values.

quadObj <- function(pars, fixed = NULL, ...) {
  p <- c(pars, fixed)
  if (p[["a"]] > 1.5) stop("outside")
  r <- c(a = p[["a"]] - 1, b = 2 * (p[["b"]] + 0.5))
  list(value = sum(r^2), gradient = c(a = 2 * r[["a"]], b = 4 * r[["b"]]),
       hessian = matrix(c(2, 0, 0, 8), 2, 2, dimnames = list(c("a", "b"), c("a", "b"))))
}

# ---- mstrust ------------------------------------------------------------

test_that("the parameter list mstrust writes with output = TRUE holds the fits", {
  d <- withr::local_tempdir()
  set.seed(4)
  fits <- mstrust(quadObj, c(a = 0, b = 0), fits = 4, sd = 2, retry = FALSE,
                  resultPath = d, name = "run", output = TRUE)
  saved <- readRDS(list.files(d, "parameterList.Rda", recursive = TRUE, full.names = TRUE))
  expect_identical(unclass(saved)[1:4], unclass(fits)[1:4])
})


test_that("mstrust routes the arguments to the optimizer, the sampler and the objective", {
  seen <- new.env()
  myopt <- function(objfun, parinit, iterlim = 1, ...) {
    seen$iterlim <- iterlim
    seen$dots <- names(list(...))
    list(argument = parinit, value = objfun(parinit, ...)$value, converged = TRUE,
         iterations = 0L)
  }
  mysample <- function(n, spread) seq_len(n) * spread
  obj <- function(pars, scale = 1, ...) list(value = scale * sum(pars^2))
  fits <- mstrust(obj, c(a = 0, b = 0), fits = 2, optmethod = myopt,
                  samplefun = mysample, spread = 0.5, iterlim = 7, scale = 10)
  expect_identical(seen$iterlim, 7)
  expect_identical(seen$dots, "scale")
  expect_equal(fits[[1]]$parinit, c(a = 0.5, b = 1))
  expect_equal(fits[[2]]$value, 12.5)

  # startFromCenter puts the first fit at the center
  fits <- mstrust(obj, c(a = 0, b = 0), fits = 2, optmethod = myopt,
                  samplefun = mysample, spread = 0.5, startFromCenter = TRUE)
  expect_equal(fits[[1]]$parinit, c(a = 0, b = 0))
  expect_equal(fits[[2]]$parinit, c(a = 0.5, b = 1))

  # a parframe center gives one fit per row
  starts <- msParframe(c(a = 0, b = 0), n = 3, sd = 1)
  fits <- mstrust(obj, starts, fits = 10, optmethod = myopt)
  expect_length(fits, 3L)
  expect_equal(fits[[3]]$parinit, as.parvec(starts, 3))
})


# ---- reduceReplicates ---------------------------------------------------

replicateData <- function() {
  data.frame(name = rep(c("A", "B"), each = 6),
             time = rep(c(0, 0, 0, 1, 1, 2), 2),
             value = c(1, 1.2, 0.9, 2, 2.4, 3, 5, 5.5, 4.5, 6, 7, 8),
             sigma = c(0.1, 0.2, 0.1, 0.2, 0.3, 0.1, 0.5, 0.4, 0.5, 0.3, 0.2, 0.6),
             condition = "ctrl",
             dose = rep(c(1, 2), each = 6),
             batch = c(1, 2, 3, 1, 2, 1, 1, 2, 3, 1, 2, 1),
             stringsAsFactors = FALSE)
}

# Columns, row names and class, independent of the order of the attributes.
pinFrame <- function(x) dput(list(columns = as.list(x), rows = attr(x, "row.names"), class = class(x)))

test_that("reduceReplicates gives mean, standard error and the stable columns", {
  d <- replicateData()
  r <- suppressMessages(reduceReplicates(d))
  expect_snapshot(pinFrame(r))
  expect_snapshot(pinFrame(suppressMessages(reduceReplicates(d, select = c("condition", "dose")))))
  expect_snapshot(pinFrame(suppressMessages(reduceReplicates(d, keep = c("batch", "nothere")))))
  expect_snapshot(pinFrame(suppressMessages(reduceReplicates(d, datatrans = "log(x)"))))
  expect_snapshot(pinFrame(suppressMessages(reduceReplicates(d, weighted = TRUE))))
  expect_snapshot(pinFrame(suppressMessages(reduceReplicates(d[, -7]))))
})


# ---- fitErrorModel ------------------------------------------------------

errorModelData <- function() {
  set.seed(11)
  mu <- rep(c(0.1, 1, 10, 100), each = 5)
  d <- data.frame(name = rep(c("y", "z"), each = 20), time = rep(rep(1:4, each = 5), 2),
                  condition = "ctrl",
                  value = c(mu, 2 * mu) + rnorm(40, sd = sqrt(0.01 + 0.04 * c(mu, 2 * mu)^2)))
  suppressMessages(reduceReplicates(d))
}

roundNumeric <- function(df) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) signif(x, 4) else x)
  df
}

test_that("fitErrorModel fits per group and returns the standard error", {
  skip_if_not_installed("optimx")
  red <- errorModelData()
  out <- fitErrorModel(red, factors = "name", par = c(s0 = -4, srel = -3))
  expect_identical(out[setdiff(names(red), "sigma")], red[setdiff(names(red), "sigma")])
  expect_snapshot(print(roundNumeric(out)))

  full <- fitErrorModel(red, factors = "name", par = c(s0 = -4, srel = -3), blather = TRUE)
  expect_identical(full$sigma, out$sigma)
  expect_identical(full$sigmaLS, red$sigma)
  expect_snapshot(print(roundNumeric(full)))

  # bounds, named or positional
  bnd <- fitErrorModel(red, factors = "name", par = c(s0 = -4, srel = -1.5),
                       lower = c(srel = -2), blather = TRUE)
  expect_equal(unique(bnd$srel), -2)
  pos <- fitErrorModel(red, factors = "name", par = c(s0 = -4, srel = -1.5),
                       lower = c(-Inf, -2), blather = TRUE)
  expect_equal(pos$srel, bnd$srel)
})

test_that("fitErrorModel optimizes with the symbolic gradient of the error model", {
  skip_if_not_installed("optimx")
  skip_if_not_installed("numDeriv")
  red <- errorModelData()
  full <- fitErrorModel(red, factors = "name", par = c(s0 = -4, srel = -3), blather = TRUE)
  rows <- red$name == "y"
  nll <- function(p) {
    v <- exp(p[1]) + exp(p[2]) * red$value[rows]^2
    sum((red$n[rows] - 1) * (log(v) + red$n[rows] * red$sigma[rows]^2 / v))
  }
  best <- unname(unlist(full[which(rows)[1], c("s0", "srel")]))
  expect_lt(max(abs(numDeriv::grad(nll, best))), 1e-3)
})


# ---- steadyStates -------------------------------------------------------

test_that("steadyStates refuses named givenCQs and returns lhs = rhs as a named vector", {
  skip_if_not(reticulate::py_module_available("sympy"))
  f <- addReaction(eqnlist(), "A", "B", "k1*A")
  f <- addReaction(f, "B", "A", "k2*B")
  expect_error(steadyStates(f, givenCQs = c(tot = "A + B = tot")), "unname")
  ss <- steadyStates(f)
  expect_snapshot(ss)
})
