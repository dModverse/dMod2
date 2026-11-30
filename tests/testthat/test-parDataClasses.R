# Parameter lists, parameter frames, parameter vectors and datalists, without compiled code.

.fitsFixture <- function() {
  f1 <- list(value = 3, argument = c(a = 1, b = 2), parinit = c(a = 0, b = 0), converged = TRUE,
             iterations = 5L, stopReason = "gradient", neval = 7L, elapsed = 0.5,
             phaseIterations = c(first = 2L, second = 3L),
             argpath = matrix(c(0, 0.5, 1, 0, 1, 2), 3, dimnames = list(NULL, c("a", "b"))))
  f2 <- list(value = 1, argument = c(a = 2, b = 3), parinit = c(a = 1, b = 1), converged = TRUE,
             iterations = 3L, stopReason = "gradient", neval = 4L,
             argpath = matrix(c(1, 2, 1, 3), 2, dimnames = list(NULL, c("a", "b"))))
  f3 <- list(value = 2, argument = c(a = 5, c = 9), parinit = c(a = 0, c = 0), converged = FALSE,
             iterations = 10L, stopReason = "iterlim")
  parlist(f1, structure("boom", class = "try-error"), f2, f3, list(error = "x"))
}

# dput with attributes in alphabetical order, at every level of a list
.canon <- function(x) {
  if (is.list(x)) x[] <- lapply(x, .canon)
  a <- attributes(x)
  if (!is.null(a)) attributes(x) <- a[order(names(a))]
  x
}
.canonDput <- function(x) dput(.canon(x))

.xdGrid <- function() {
  as.datalist(data.frame(name = rep(c("A", "B"), 4), time = rep(0:1, each = 2), value = 1:8,
                         sigma = 0.5, lloq = c(-Inf, -Inf, 3.5, -Inf),
                         dose = rep(c(1, 2), each = 4)), splitBy = "dose")
}

test_that("as.parframe of a parlist", {
  fits <- .fitsFixture()
  attr(fits, "run") <- "r1"
  expect_snapshot(.canonDput(as.parframe(fits)))
  expect_snapshot(.canonDput(as.parframe(fits, sortBy = "iterations")))
})

test_that("as.parvec of a parframe warns for an unconverged fit", {
  pf <- parframe(data.frame(value = c(2, 1), converged = c(TRUE, FALSE), a = 1:2),
                 parameters = "a", metanames = c("value", "converged"))
  expect_warning(v <- as.parvec(pf), "unconverged")
  expect_equal(unname(v), 2)
  expect_no_warning(as.parvec(pf, 2))
})

test_that("subsetting a parvec", {
  d <- matrix(c(1, 0, 0, 0, 2, 0), 3, dimnames = list(c("a", "b", "c"), c("u", "v")))
  x <- as.parvec(c(a = 1, b = 2, c = 3), deriv = d)
  expect_snapshot(.canonDput(unclass(x[c("b", "c")])))
  expect_snapshot(.canonDput(unclass(x["a", drop = TRUE])))
  expect_identical(x[c("a", "b", "c")], x)
})

test_that("renaming a datalist renames the grid", {
  dl <- .xdGrid()
  names(dl) <- c("lo", "hi")
  expect_snapshot(.canonDput(dl))
  dl <- datalist(C1 = data.frame(name = "A", time = 0, value = 1))
  names(dl) <- "X"
  expect_snapshot(.canonDput(attr(dl, "condition.grid")))
})

test_that("c() of datalists combines the grids", {
  d <- .xdGrid()
  e <- datalist(C3 = data.frame(name = "A", time = 0, value = 9, sigma = 1))
  expect_snapshot(.canonDput(c(d, e)))
  expect_snapshot(.canonDput(c(d[1], d[2])))
  expect_error(c(d, d), "conditions are duplicated: 1, 2")
})

