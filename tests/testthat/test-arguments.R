# Argument checks across the API.

test_that("plotArray takes more simulations than the profile has points", {
  times <- 0:5
  grid <- data.frame(name = "A", time = times, row.names = paste0("A", times))
  x <- Xd(grid)
  pars <- structure(exp(-times / 2), names = getParameters(x))
  profs <- profile(constraintL2(mu = pars, sigma = 0.1), pars, whichPar = "A2",
                   limits = c(-1, 1), cores = 1)
  expect_s3_class(plotArray("A2", profs, x, times, covtable = NULL, nSim = 100),
                  "ggplot")
})

test_that("define and insert take the transformation first and refuse the other order", {
  tr <- c(a = "a", b = "b")
  expect_identical(insert(tr, "x <- exp(x)", x = "a"), c(a = "exp(a)", b = "b"))
  expect_error(insert("x <- exp(x)", tr, x = "a"), "\\(trafo, expr\\)")
  expect_error(define("x <- exp(x)", tr, x = "a"), "\\(trafo, expr\\)")
})

test_that("a substitution is written with <-; ~ and formulas are refused", {
  tr <- c(a = "a", b = "b")
  expect_identical(insert(tr, "a <- b + 1"), c(a = "b + 1", b = "b"))
  expect_error(insert(tr, "a ~ b"), "reserved for model formulas")
  expect_error(define(tr, a ~ b), "reserved for model formulas")
  expect_error(insert(tr, "a == b"), "lhs <- rhs")
})

test_that("a transformation started from NULL keeps the right-hand side", {
  expect_equal(unclass(define(NULL, "x <- exp(x)", x = c("a", "b"))),
               c(a = "exp(a)", b = "exp(b)"))
  expect_equal(unclass(insert(NULL, "x <- exp(x)", x = "a")), c(a = "exp(a)"))
})

test_that("msParframe leaves the global RNG alone", {
  set.seed(7)
  before <- .Random.seed
  msParframe(c(a = 0, b = 1), n = 3, seed = 1)
  expect_identical(.Random.seed, before)
})

