test_that("SAEM reports convergence by the Monte Carlo gap also where the burn-in ends at nBurnin", {
  dir <- file.path(tempdir(), "saemconv")
  dir.create(dir, showWarnings = FALSE)
  withr::local_dir(dir)
  groups <- paste0("s", 1:8)
  tab <- data.frame(ID = groups, row.names = groups)
  tr <- insert(branch(define(NULL, "x <- x", x = "a"), table = tab), a ~ 1 + (1 | ID))
  g <- Y(c(y = "a"), f = NULL, parameters = "a", compile = FALSE, modelname = "saemconv_g")
  p <- P(tr, method = "explicit", compile = FALSE, modelname = "saemconv_p")
  compile(g, p, output = "saemconv")
  q <- qnorm(ppoints(8))
  data <- as.datalist(do.call(rbind, lapply(seq_along(groups), function(i)
    data.frame(name = "y", time = 0:2, value = 1 + 0.7 * q[i] + c(-0.3, 0, 0.3), sigma = 0.3,
               condition = groups[i]))))
  obj <- normL2(data, g * Xt() * p)
  set.seed(1)
  # a burn-in shorter than `window` ends at nBurnin, the averaging on the gap
  fit <- em(obj, randomEffects(p), c(a = 0.5), method = "saem", verbose = FALSE,
            control = list(saem = list(nBurnin = 10, nEM = 3000)))
  expect_lt(nrow(fit$stageTrace), 3010)
  expect_lte(utils::tail(fit$stageTrace$mcGap, 1), 0.05)
  expect_true(fit$converged)
  # toward a standard deviation of 0 the score on the log scale vanishes, no optimum
  data <- as.datalist(do.call(rbind, lapply(seq_along(groups), function(i)
    data.frame(name = "y", time = 0:2, value = 1 + 0.3 * q[i] + c(-0.3, 0, 0.3), sigma = 0.3,
               condition = groups[i]))))
  obj <- normL2(data, g * Xt() * p)
  near0 <- function(sd) {
    set.seed(1)
    em(obj, randomEffects(p), c(a = 1, omega_a_a = log(sd)), method = "saem", verbose = FALSE,
       control = list(boundary = FALSE, saem = list(nBurnin = 10, nEM = 3000)))
  }
  best <- near0(0.1)
  expect_true(best$converged)
  small <- near0(0.03)
  expect_true(!small$converged || small$value - best$value < 0.5)
})

test_that("the long-run variance of an AR(1) series is the variance of the mean", {
  # x_k = rho x_(k-1) + e_k: n Var(mean) -> s^2 / (1 - rho)^2, tau = (1 + rho) / (1 - rho)
  set.seed(1)
  n <- 20000L
  for (rho in c(0, 0.5, 0.9)) {
    x <- as.numeric(stats::filter(rnorm(n), rho, method = "recursive"))
    lr <- dMod2:::.longRunVariance(x)
    expect_equal(lr[["var"]] * n, 1 / (1 - rho)^2, tolerance = 0.15)
    expect_equal(lr[["tau"]], (1 + rho) / (1 - rho), tolerance = 0.15)
  }
})

test_that("independence steps leave a state of small mass far from the mode and sample the target", {
  set.seed(1)
  G <- 200L
  # a normal at 0 with sd 0.1 and a secondary mode at 3 of relative mass exp(-10)
  density <- function(eta) -2 * log(stats::dnorm(eta[, 1], 0, 0.1) + exp(-10) * stats::dnorm(eta[, 1], 3, 0.1))
  eta <- matrix(3, G, 1L)
  out <- dMod2:::.metropolisGroups(density, eta, density(eta), 2000L, modes = matrix(0, G, 1L),
                                   chol = rep(list(matrix(sqrt(1.5) * 0.1)), G))
  expect_true(all(abs(out$eta[, 1]) < 1))
  expect_equal(mean(out$eta[, 1]), 0, tolerance = 0.03)
  expect_equal(stats::sd(out$eta[, 1]), 0.1, tolerance = 0.2)
})
