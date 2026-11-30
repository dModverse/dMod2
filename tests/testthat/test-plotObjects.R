# The plotted data of the prediction, data, flux, residual and path plots. No compiled code.

pdf(NULL)

.grid2 <- function(times = 0:3) {
  g <- data.frame(name = rep(c("A", "B"), each = length(times)), time = rep(times, 2))
  rownames(g) <- paste0(g$name, g$time)
  g
}
.x2 <- function(conditions = "C1") Reduce(`+`, lapply(conditions, function(C) Xd(.grid2(), C)))
.pars2 <- c(A0 = 1, A1 = 0.5, A2 = 0.25, A3 = 0.125, B0 = 0, B1 = 0.3, B2 = 0.6, B3 = 0.9)
.data2 <- function(conditions = "C1") as.datalist(do.call(rbind, lapply(conditions, function(C)
  data.frame(name = "A", time = 0:3, value = c(1, 0.6, 0.2, 0.1), sigma = 0.1, condition = C,
             dose = match(C, c("C1", "C2"))))),
  splitBy = "condition", keepCovariates = "dose")

# sigma from a constant error model, one prdframe per condition
.errfn <- function(out, pars, conditions = NULL, ...) {
  s <- out
  s[, -1] <- 0.2
  setNames(list(prdframe(s, parameters = pars)), conditions)
}

test_that("plotCombined plots the predictions and the data with their sigmas", {
  pred <- .x2(c("C1", "C2"))(0:3, .pars2)
  p <- plotCombined(pred, .data2(c("C1", "C2")))
  d <- p$data
  expect_true(all(is.na(d$sigma[1:16])))
  expect_equal(d$value[d$name == "B" & d$condition == "C2"], c(0, 0.3, 0.6, 0.9))
  expect_equal(d$sigma[17:24], rep(0.1, 8))
  expect_equal(d$dose[17:24], rep(1:2, each = 4))
  expect_equal(p$layers[[1]]$data$value, d$value[1:16])
  expect_equal(p$layers[[2]]$data$bloq, rep("no", 8))
})

test_that("plotCombined subsets and transforms", {
  pred <- .x2()(0:3, .pars2)
  p <- plotCombined(pred, .data2(), name == "A", time > 0,
                    transform = list(A = "log(x)"),
                    aesthetics = list(linetype = "name", color = "dose"))
  d <- p$data
  expect_equal(unique(as.character(d$name)), "A")
  expect_equal(d$value, log(c(0.5, 0.25, 0.125, 0.6, 0.2, 0.1)))
  expect_equal(d$sigma, c(NA, NA, NA, 0.1 / c(0.6, 0.2, 0.1)))
})

test_that("plotCombined marks data below the limit of quantification", {
  pred <- .x2()(0:3, .pars2)
  data <- .data2()
  data[[1]]$lloq <- 0.15
  p <- plotCombined(pred, data)
  expect_equal(p$layers[[2]]$data$bloq, c("no", "no", "no", "yes"))
})

test_that("plot() of a prdframe and a data frame takes a subset", {
  pred <- .x2()(0:3, .pars2)[[1]]
  d <- data.frame(name = "A", time = 0:3, value = 1, sigma = 0.1)
  p <- plot(pred, d, time < 3, facet = "wrap_plain")
  expect_equal(max(p$data$time), 2)
})

test_that("plotPrediction keeps the data, subsets and transforms", {
  pred <- .x2(c("C1", "C2"))(0:3, .pars2)
  p <- plotPrediction(pred, condition == "C2", name == "A", facet = "grid", scales = "free_x",
                      transform = list(A = "2*x"))
  expect_equal(attr(p, "data")$value, 2 * c(1, 0.5, 0.25, 0.125))
})

test_that("plotPrediction takes the sigma of an error model", {
  pred <- .x2()(0:3, .pars2)
  p <- plotPrediction(pred, errfn = .errfn)
  expect_equal(attr(p, "data")$sigma, rep(0.2, 8))
})

# sigma for A only, as for an error model that leaves an observable without one
.errfnA <- function(out, pars, conditions = NULL, ...) {
  s <- out
  s[, -1] <- NA_real_
  s[, "A"] <- 0.2
  setNames(list(prdframe(s, parameters = pars)), conditions)
}

test_that("the sigma band leaves out the observables without a sigma", {
  pred <- .x2()(0:3, .pars2)
  p <- plotCombined(pred, .data2(), errfn = .errfnA)
  expect_equal(unique(as.character(p$layers[[1]]$data$name)), "A")
  p <- plotPrediction(pred, errfn = .errfnA)
})

test_that("plotData of a data frame splits it into conditions", {
  d <- data.frame(name = "A", time = 0:3, value = 1:4, sigma = 0.1,
                  condition = rep(c("u", "v"), each = 2))
  p <- plotData(d, time > 0)
  expect_equal(as.character(p$data$condition), c("u", "v", "v"))
  expect_equal(p$data$value, 2:4)
})

test_that("plotFluxes stacks the fluxes of every condition", {
  x <- .x2(c("C1", "C2"))
  p <- plotFluxes(.pars2, x, 0:3, c(prod = "A0", deg = "0.5*A*B", "Heaviside(time - 1)"))
  out <- attr(p, "out")
  expect_equal(out$condition, rep(c("C1", "C2"), each = 12))
  A <- c(1, 0.5, 0.25, 0.125); B <- c(0, 0.3, 0.6, 0.9)
  expect_equal(out$value[1:12], c(rep(1, 4), 0.5 * A * B, c(0, 0.5, 1, 1)))
})

test_that("plotFluxes evaluates unnamed fluxes and passes the arguments to x", {
  x <- .x2(c("C1", "C2"))
  p <- plotFluxes(.pars2, function(...) unname(x(...)), 0:1,
                  list("piecewise(1, time < 1, 2)", "exp10(B1)"), legendTitle = "F")
  out <- attr(p, "out")
  expect_equal(out$value[1:4], c(1, 2, 10^0.3, 10^0.3))
  p <- plotFluxes(.pars2, x, 0:1, c(f = "A"), conditions = "C2")
  expect_equal(unique(attr(p, "out")$condition), "C2")
})

test_that("plotResiduals sums squared weighted residuals per split", {
  x <- .x2(c("C1", "C2"))
  data <- .data2(c("C1", "C2"))
  pf <- parframe(rbind(data.frame(value = 1, as.list(.pars2)),
                       data.frame(value = 2, as.list(.pars2 * 2))),
                 parameters = names(.pars2), metanames = "value")
  r0 <- ((c(1, 0.5, 0.25, 0.125) - c(1, 0.6, 0.2, 0.1)) / 0.1)^2
  r1 <- ((2 * c(1, 0.5, 0.25, 0.125) - c(1, 0.6, 0.2, 0.1)) / 0.1)^2

  p <- plotResiduals(pf, x, data)
  out <- attr(p, "out")
  expect_equal(out, data.frame(condition = names(data), res = sum(r0) + sum(r1)))

  p <- plotResiduals(pf, x, data, split = c("time", "index", "condition"))
  out <- attr(p, "out")
  expect_equal(out$index, rep(rep(c("1", "2"), each = 2), 4))
  expect_equal(out$res[out$condition == "C1"], c(rbind(r0, r1)))
})

test_that("plotResiduals adds log(sigma^2) of an error model and uses the index column", {
  x <- .x2()
  data <- .data2()
  data[[1]]$sigma[2:4] <- NA
  pf <- parframe(data.frame(value = 1, index = 7L, as.list(.pars2)),
                 parameters = names(.pars2), metanames = c("value", "index"))
  s <- c(0.1, 0.2, 0.2, 0.2)
  r <- ((c(1, 0.5, 0.25, 0.125) - c(1, 0.6, 0.2, 0.1)) / s)^2 + log(s^2)
  out <- attr(plotResiduals(pf, x, data, split = c("name", "index"), errmodel = .errfn), "out")
  expect_equal(out$res, sum(r))
})

.profA2 <- function(scale = 1) {
  times <- 0:5
  x <- Xd(data.frame(name = "A", time = times, row.names = paste0("A", times)))
  pars <- structure(exp(-times / 2), names = getParameters(x))
  list(x = x, pars = pars,
       profs = profile(constraintL2(mu = pars, sigma = 0.1), pars, whichPar = "A2",
                       limits = c(-1, 1), cores = 1))
}

test_that("plotArray predicts along the profile at the profiled parameter values", {
  pr <- .profA2()
  p <- plotArray("A2", pr$profs, pr$x, c(0, 2, 4), nSim = 3)
  d <- p$data
  expect_equal(d$set, rep(1:3, each = 3))
  expect_equal(d$ParValue[1], pr$pars[["A2"]])
  expect_true(all(diff(unique(d$ParValue)) > 0))
  expect_equal(d$value[d$time == 2], unique(d$ParValue))
  down <- plotArray("A2", pr$profs, pr$x, 4, direction = "down", nSim = 2)$data
  expect_true(all(diff(down$ParValue) < 0))
})

test_that("plotArray merges a covariate table and warns about a failing set", {
  pr <- .profA2()
  cov <- data.frame(dose = 3, row.names = "1")
  p <- plotArray("A2", pr$profs, pr$x, 0:1, dose == 3, covtable = cov, nSim = 2)
  # the prediction fails at the profiled value of the second set
  full <- plotArray("A2", pr$profs, pr$x, 0:1, nSim = 3)$data
  second <- unique(full$ParValue[full$set == 2])
  prd <- function(times, pars, ...) {
    if (isTRUE(all.equal(as.numeric(pars["A2"]), second))) stop("boom")
    pr$x(times, pars, ...)
  }
  expect_warning(p <- plotArray("A2", pr$profs, prd, 0:1, nSim = 3),
                 "parameter set 2 failed: boom")
  expect_equal(unique(p$data$set), c(1, 3))
})

test_that("plotPaths draws the paths of each pair, relative or absolute", {
  pars <- c(a = 1, b = 0.5)
  profs <- profile(constraintL2(mu = pars, sigma = 0.1), pars, whichPar = c("a", "b"),
                   limits = c(-1, 1), cores = 1)
  p <- plotPaths(profs)
  d <- attr(p, "data")

  p <- plotPaths(profs, name == "a", relative = FALSE, scales = "free")
  d <- attr(p, "data")
  expect_equal(unique(d$name), "a")
  expect_equal(range(d$x[d$combination == "a - \nb"]), range(profs$a[profs$whichPar == "a"]))
})

test_that("predict() returns one block per parameter row with the data as attribute", {
  x <- .x2(c("C1", "C2"))
  pf <- parframe(rbind(data.frame(value = 3, as.list(.pars2)),
                       data.frame(value = 4, as.list(.pars2 * 2))),
                 parameters = names(.pars2), metanames = "value")
  r <- predict(x, times = c(0, 3), pars = pf, data = .data2(c("C1", "C2")))
  expect_equal(r$value[r$.value == 4 & r$name == "B" & r$condition == "C2"], c(0, 1.8))
  expect_equal(r$dose, ifelse(r$condition == "C1", 1, 2))

  r <- predict(x, times = 0, pars = pf, conditions = "C2", data = .data2(c("C1", "C2")))
  expect_equal(unique(r$condition), "C2")
  expect_equal(unique(attr(r, "data")$condition), "C2")

  r <- predict(x, times = 0, pars = pf[1, ])
  expect_equal(attr(r, "data"), data.frame())
  expect_equal(r$.value, rep(3, 4))
})
