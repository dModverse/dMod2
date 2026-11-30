# Data, parameter and fit classes, without compiled code.

.dlGrid <- function() {
  as.datalist(data.frame(name = "A", time = rep(0:1, 2), value = 1:4, sigma = 1,
                         dose = rep(c(1, 2), each = 2)), splitBy = "dose")
}

test_that("lloq = NA means no limit of quantification", {
  d <- data.frame(name = "A", time = 0:2, value = c(1, 2, 3), sigma = 1, condition = "C1")
  x <- Xd(data.frame(name = "A", time = 0:2, row.names = c("a0", "a1", "a2")), condition = "C1")
  p <- c(a0 = 0, a1 = 0, a2 = 0)
  ref <- normL2(as.datalist(transform(d, lloq = -Inf)), x)(p)$value
  expect_equal(normL2(as.datalist(transform(d, lloq = NA)), x)(p)$value, ref)
})

test_that("renaming a datalist renames the conditions of the data frame", {
  dl <- as.datalist(data.frame(name = "A", time = 0, value = 1:2, sigma = 1, condition = c("C1", "C2")))
  names(dl) <- c("low", "high")
  expect_equal(unique(as.data.frame(dl)$condition), c("low", "high"))
})

test_that("subset of a datalist keeps the condition grid", {
  dl <- subset(.dlGrid(), time > 0)
  expect_equal(attr(dl, "condition.grid")$dose, c(1, 2))
})

test_that("reduceReplicates keeps the levels of factor columns", {
  d <- data.frame(name = "A", time = 0, value = c(1, 3, 2, 4),
                  condition = factor(c("ctrl", "ctrl", "treat", "treat")))
  r <- suppressMessages(reduceReplicates(d))
  expect_setequal(as.character(r$condition), c("ctrl", "treat"))
})

test_that("covariates of a data frame are read for any number of covariates", {
  d <- data.frame(name = "A", time = 0, value = 1:2, condition = c("C1", "C2"), dose = c(1, 2))
  cv <- covariates(d)
  expect_equal(rownames(cv), c("C1", "C2"))
  expect_equal(cv$dose, c(1, 2))
  expect_equal(nrow(covariates(d[, 1:4])), 2L)
})

test_that("wide2long refuses duplicated names", {
  expect_error(dMod2:::.wide2long(cbind(time = 0:1, A = 1:2, A = 3:4)), "A")
})

test_that("as.parvec of a parframe checks the index", {
  pf <- parframe(data.frame(value = 1:3, converged = TRUE, a = 4:6), parameters = "a",
                 metanames = c("value", "converged"))
  expect_equal(unname(as.parvec(pf, 2)), 5)
  expect_error(as.parvec(pf, 10), "3")
  expect_error(as.parvec(pf, 0))
})

test_that("c() of datalists refuses a condition twice", {
  d <- datalist(C1 = data.frame(name = "A", time = 0, value = 1, sigma = 1))
  expect_error(c(d, d), "duplicated")
})

test_that("as.datalist refuses condition names that collide", {
  df <- data.frame(name = "A", time = 0, value = 1, sigma = 1,
                   a = c("x_y", "x"), b = c("z", "y_z"))
  expect_error(as.datalist(df), "same condition name")
})

test_that("subset() of a parframe takes all expressions in the caller's frame", {
  pf <- parframe(data.frame(value = c(10, 15, 40, NA), converged = c(TRUE, TRUE, TRUE, FALSE),
                            a = 1:4), metanames = c("value", "converged"))
  expect_equal(subset(pf, converged, value < 20)$value, c(10, 15))
  cut <- 20
  f <- function(pf) { cut <- 12; subset(pf, value < cut) }
  expect_equal(f(pf)$value, 10)
  expect_equal(subset(pf, value > 12)$value, c(15, 40))
  g <- function(pf) { lim <- 12; plotValues(pf, value < lim) }
  expect_s3_class(g(pf), "ggplot")
})

test_that("a parlist binds fits with different parameters", {
  f1 <- list(value = 1, argument = c(a = 1), converged = TRUE, iterations = 1)
  f2 <- list(value = 2, argument = c(a = 2, b = 3), converged = TRUE, iterations = 1)
  pf <- as.parframe(parlist(f1, f2))
  expect_true(is.na(pf$b[1]))
})
