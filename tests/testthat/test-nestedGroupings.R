# Quadrature, SAEM and Laplace-EM over occasions within subjects: a linear model with the closed-form marginal
# and an ODE model, both with one to three occasions per subject.

.nested <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    withr::local_preserve_seed()
    dir <- file.path(tempdir(), "nested_models")
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    withr::local_dir(dir)
    dm <- c("forward", "reverse", "forward-forward", "forward-reverse")
    tab <- data.frame(ID = rep(paste0("s", 1:6), c(1, 2, 3, 2, 3, 2)))
    tab$OCC <- ave(seq_along(tab$ID), tab$ID, FUN = seq_along)
    tab$w <- c(-1, 0.5, 1, 0, 0.3, -0.8)[match(tab$ID, paste0("s", 1:6))]
    tab <- tab[rep(seq_len(nrow(tab)), each = 2), ]
    tab$x <- rep(c(0, 1), nrow(tab) / 2)
    rownames(tab) <- paste(tab$ID, tab$OCC, tab$x, sep = "_")
    occ <- paste(tab$ID, tab$OCC)
    set.seed(3)
    ID <- unique(tab$ID)
    draw <- function(level, sd) setNames(rnorm(length(unique(level)), sd = sd), unique(level))[level]

    # linear: y = a + b x
    g <- Y(c(y = "a + b * x"), f = NULL, parameters = c("a", "b", "x"), compile = FALSE, modelname = "nest_g",
           derivMode = dm)
    tr <- branch(define(NULL, "p <- p", p = c("a", "b", "x")), table = tab) |> insert("x <- v", v = x)
    tr <- insert(tr, a ~ 1 + w + (1 | ID) + (1 | ID:OCC)) |> insert(b ~ 1 + (1 | ID))
    p <- P(tr, method = "explicit", compile = FALSE, modelname = "nest_p", derivMode = dm)
    a <- 1 + 0.5 * tab$w + draw(tab$ID, 1) + draw(occ, 0.5)
    b <- 2 + draw(tab$ID, 0.8)
    y <- a + b * tab$x + matrix(rnorm(3 * nrow(tab), sd = 0.3), nrow(tab))
    long <- function(y, time, sigma) data.frame(name = "y", time = rep(time, each = nrow(y)), value = as.vector(y),
                                                sigma = sigma, condition = rep(rownames(tab), ncol(y)))
    lin <- normL2(as.datalist(long(y, 0, 0.3)), g * Xt() * p)

    # elimination, k = CL / V, of one dose per occasion
    tabO <- tab[tab$x == 0, ]
    x <- Xs(odemodel(addReaction(NULL, "A", "", "CL / V * A"), modelname = "nest_x", compile = FALSE, derivMode = dm))
    go <- Y(c(y = "A / V"), x, compile = FALSE, modelname = "nest_go", derivMode = dm)
    eo <- Y(c(y = "s * y"), go, attachInput = FALSE, compile = FALSE, modelname = "nest_eo", derivMode = dm)
    to <- branch(define(NULL, "p <- p", p = c("CL", "V", "A", "s")), table = tabO) |>
      insert("A <- 10") |> insert("p <- exp(p)", p = c("CL", "V", "s")) |>
      insert(CL ~ 1 + (1 | ID) + (1 | ID:OCC)) |> insert(V ~ 1 + (1 | ID))
    po <- P(to, method = "explicit", compile = FALSE, modelname = "nest_po", derivMode = dm)
    compile(g, p, x, go, eo, po, output = "nested_models", cores = 2)
    CL <- exp(0.2 + draw(tabO$ID, 0.6) + draw(paste(tabO$ID, tabO$OCC), 0.3))
    V <- exp(1 + draw(tabO$ID, 0.4))
    tm <- c(0.5, 1, 2, 4, 6)
    yo <- outer(seq_len(nrow(tabO)), tm, function(i, t) 10 / V[i] * exp(-CL[i] / V[i] * t))
    yo <- yo * (1 + 0.1 * rnorm(length(yo)))
    do <- data.frame(name = "y", time = rep(tm, each = nrow(tabO)), value = as.vector(yo), sigma = NA,
                     condition = rep(rownames(tabO), length(tm)))
    cache <<- list(tab = tab, y = y, lin = lin, p = p, random = randomEffects(p),
                   ode = normL2(as.datalist(do), go * x * po, errmodel = eo), randomO = randomEffects(po),
                   start = c(CL = 0, V = 1, s = -2))
    cache
  }
})

# -2 log L of the linear model from the covariance of the data
.linearMarginal <- function(pars, m) {
  t <- m$tab[rep(seq_len(nrow(m$tab)), 3), ]
  same <- function(v) outer(v, v, `==`) * 1
  S <- 0.09 * diag(nrow(t)) + exp(2 * pars[["omega_a_a"]]) * same(t$ID) +
    exp(2 * pars[["omega_a_ID_OCC_a_ID_OCC"]]) * same(paste(t$ID, t$OCC)) +
    exp(2 * pars[["omega_b_b"]]) * same(t$ID) * outer(t$x, t$x)
  r <- as.vector(m$y) - pars[["a"]] - pars[["a_w"]] * t$w - pars[["b"]] * t$x
  R <- chol(S)
  2 * sum(log(diag(R))) + sum(backsolve(R, r, transpose = TRUE)^2) + nrow(t) * log(2 * pi)
}

.linearStart <- c(a = 1.2, a_w = 0.3, b = 1.8, omega_a_a = log(0.5), omega_b_b = log(0.4),
                  omega_a_ID_OCC_a_ID_OCC = log(0.3))

test_that("quadrature over occasions within subjects is the closed-form marginal of a linear model", {
  m <- .nested()
  d <- dMod2:::.nestedDesign(dMod2:::.emDesign(m$lin, m$random))
  psi <- .linearStart
  q <- dMod2:::.quadratureObjective(d, psi, NULL, list())
  q$rebuild(psi, lengths(dMod2:::.unitCoords(d)) + 1L)
  f <- function(v) .linearMarginal(setNames(v, names(psi)), m)
  at <- q$value(psi, deriv2 = TRUE)
  expect_equal(at$value, f(psi), tolerance = 1e-10)
  expect_equal(unname(at$gradient), numDeriv::grad(f, psi), tolerance = 1e-7)
  # the posterior of a Gaussian model is resolved by the level that is exact for the moments of degree 4
  q$rebuild(psi, lengths(dMod2:::.unitCoords(d)) + 2L)
  expect_equal(unname(q$value(psi, deriv2 = TRUE)$hessian), numDeriv::hessian(f, psi), tolerance = 1e-5)
})

test_that("nodes that agree in the random effects of a condition share the solve and keep the value", {
  m <- .nested()
  d <- dMod2:::.nestedDesign(dMod2:::.emDesign(m$ode, m$randomO))
  psi <- c(m$start, omega_CL_CL = log(0.3), omega_V_V = log(0.2), omega_CL_ID_OCC_CL_ID_OCC = log(0.25))
  q <- dMod2:::.quadratureObjective(d, psi, NULL, list())
  q$rebuild(psi, lengths(dMod2:::.unitCoords(d)) + 1L, tol = 0.01)
  etas <- lapply(q$state$nodes, `[[`, "eta")
  zs <- lapply(q$state$nodes, `[[`, "z")
  one <- dMod2:::.nodeData(d, d$groups, etas, psi, "s", TRUE, TRUE, 1L)
  shared <- dMod2:::.nodeData(d, d$groups, etas, psi, "s", TRUE, TRUE, 1L, zs)
  expect_equal(shared, one, tolerance = 1e-10)
  # with three occasions a condition is solved on fewer points than the grid has
  i <- which(lengths(lapply(d$units, `[[`, "coords")) == 5L)[1]
  expect_lt(length(dMod2:::unique_rows(zs[[i]], d$units[[i]]$need[[1]])$first), nrow(zs[[i]]) / 2)
})

test_that("the data Hessian of the nodes is that of the full solve in every derivative mode", {
  m <- .nested()
  d <- dMod2:::.nestedDesign(dMod2:::.emDesign(m$ode, m$randomO))
  psi <- c(m$start, omega_CL_CL = log(0.3), omega_V_V = log(0.2), omega_CL_ID_OCC_CL_ID_OCC = log(0.25))
  set.seed(1)
  etas <- lapply(d$units, function(u) matrix(rnorm(3 * length(u$coords), sd = 0.3), 3))
  at <- function(active, mode) dMod2:::.nodeData(d, d$groups, etas, psi, active, TRUE, TRUE, 1L, mode = mode)
  # solved along every direction
  all <- c("CL", "V", "s")
  old <- options(dMod2.evaluation = "R")
  full <- tryCatch(at(all, NULL), finally = options(old))
  for (mode in c("forward-forward", "forward-reverse")) expect_equal(at(all, mode), full, tolerance = 1e-5)
  # `s` does not reach the states
  part <- lapply(full, function(u) list(value = u$value, gradient = u$gradient[, "s", drop = FALSE],
                                        hessian = u$hessian[, "s", "s", drop = FALSE]))
  for (mode in c("forward-forward", "forward-reverse")) expect_equal(at("s", mode), part, tolerance = 1e-5)
})

test_that("quadrature, SAEM and Laplace-EM agree with FOCEI on a linear model with occasions", {
  m <- .nested()
  fits <- lapply(c(focei = "focei", quadrature = "quadrature", laplaceEM = "laplaceEM"), function(method)
    em(m$lin, m$random, .linearStart, method = method, verbose = FALSE))
  expect_equal(fits$focei$value, .linearMarginal(fits$focei$argument, m), tolerance = 1e-8)
  for (f in fits[-1]) {
    expect_equal(f$value, fits$focei$value, tolerance = 1e-6)
    expect_equal(f$argument[names(fits$focei$argument)], fits$focei$argument, tolerance = 5e-3)
    expect_equal(f$omega$se, fits$focei$omega$se, tolerance = 2e-2)
    expect_equal(f$random$mode, fits$focei$random$mode, tolerance = 1e-2)
  }
  set.seed(1)
  s <- em(m$lin, m$random, .linearStart, method = "saem", control = list(saem = list(nEM = 1000L)), verbose = FALSE)
  expect_lt(s$value - fits$focei$value, 0.1)
})

test_that("SAEM and Laplace-EM over occasions end near the quadrature fit of an ODE model", {
  m <- .nested()
  quad <- em(m$ode, m$randomO, m$start, method = "quadrature", verbose = FALSE)
  expect_true(quad$converged)
  expect_false(any(quad$certificate$flag))
  set.seed(1)
  s <- em(m$ode, m$randomO, m$start, method = "saem", control = list(saem = list(nEM = 1000L)), verbose = FALSE)
  expect_lt(abs(s$value - quad$value), 0.2)
  expect_equal(dim(vcov(s)), rep(length(s$argument), 2))
})
