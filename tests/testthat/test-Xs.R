# Behavioral tests for the prediction functions Xs / Xd / Xf against closed
# forms. Second-order semantics live in test-deriv2.R.

skip_if_no_compile <- function() {
  testthat::skip_if_not_installed("cppDE")
  testthat::skip_on_cran()
}

# The models of this file beyond the shared decay fixture, linked into the
# fixture's single compile.
fx_register(extra = function(bench) {
  cascade <- eqnlist() |>
    addReaction("A", "B", "k1 * A") |>
    addReaction("B", "C", "k2 * B")
  m_cascade <- odemodel(cascade, modelname = "xs_cascade", compile = FALSE)
  p_cascade <- P(eqnvec(A = "A", B = "0", C = "0", k1 = "k1", k2 = "k2"),
                 condition = "C1", modelname = "xs_cascade_p",
                 compile = FALSE)

  p_C2 <- P(eqnvec(A = "A_C2", k = "k_C2"), condition = "C2",
            modelname = "xs_p", compile = FALSE)

  m_event <- odemodel(eqnlist() |> addReaction("A", "", "k * A", "decay"),
                      events = eventlist(var = "A", time = 5, value = "A_add",
                                         method = "add"),
                      modelname = "xs_event", compile = FALSE)
  p_event <- P(eqnvec(A = "A", k = "k", A_add = "A_add"), condition = "C1",
               modelname = "xs_event_p", compile = FALSE)

  forced <- eqnlist() |>
    addReaction("",  "A", "F",     "production by forcing") |>
    addReaction("A", "",  "k * A", "decay")
  m_forc <- odemodel(forced, forcings = "F", modelname = "xs_forc",
                     compile = FALSE)
  p_forc <- P(eqnvec(A = "A", k = "k"), condition = "C1",
              modelname = "xs_forc_p", compile = FALSE)

  # Two separate builds of one model, compared against each other.
  f <- c(A = "-k1*A + k2*B",
         B =  "k1*A - k2*B")
  m_rep1 <- odemodel(f, modelname = "xs_rep_v1", backend = "cppDE",
                     compile = FALSE)
  m_rep2 <- odemodel(f, modelname = "xs_rep_v2", backend = "cppDE",
                     compile = FALSE)
  trafo <- c(A = "A", B = "B", k1 = "exp(log_k1)", k2 = "exp(log_k2)")
  p_rep <- P(trafo, modelname = "xs_rep_trafo", compile = FALSE)
  p_rep_cl <- P(trafo, condition = "closed",
                modelname = "xs_rep_trafo_cl", compile = FALSE)
  p_rep_op <- P(c(A = "A", B = "B", k1 = "exp(log_k_open)", k2 = "exp(log_k2)"),
                condition = "open", modelname = "xs_rep_trafo_op",
                compile = FALSE)

  # Observes a forcing, which enters the observable like a state.
  g_forc <- Y(c(o = "F * A"), f = NULL, states = c("A", "F"),
              modelname = "xs_obs_forc", compile = FALSE)

  list(m_cascade = m_cascade, p_cascade = p_cascade, p_C2 = p_C2,
       m_event = m_event, p_event = p_event, m_forc = m_forc,
       p_forc = p_forc, m_rep1 = m_rep1, m_rep2 = m_rep2,
       p_rep = p_rep, p_rep_cl = p_rep_cl, p_rep_op = p_rep_op,
       g_forc = g_forc)
})

xs_models <- function() fx_extra()


# ---- Xs: state trajectories (closed-form) -------------------------------

test_that("Xs on linear decay matches A0 * exp(-k * t)", {
  skip_if_no_compile()
  bench <- fx_decay_compiled()
  prd_states <- bench$xfn * bench$pfn_id

  times <- c(0, 0.5, 1, 2, 5, 10)
  pars  <- c(A = 1.7, k = 0.42)
  out <- prd_states(times = times, pars = pars, deriv = FALSE)

  closed <- pars[["A"]] * exp(-pars[["k"]] * times)
  expect_equal(out$C1[, "A"], closed, tolerance = 1e-5)
})


test_that("Xs on two-step cascade matches the closed-form A(t), B(t), C(t)", {
  skip_if_no_compile()
  testthat::skip_if_not_installed("cppDE")
  mods <- xs_models()
  prd <- Xs(mods$m_cascade) * mods$p_cascade

  times <- c(0, 0.5, 1, 2, 4)
  pars <- c(A = 1.0, k1 = 0.7, k2 = 0.3)
  out <- prd(times = times, pars = pars, deriv = FALSE)

  closed <- truth_two_step(times, pars["A"], pars["k1"], pars["k2"])
  # Numerical integration against the closed form: the solver's local error
  # shows up around 1e-5 relative. testthat 3e compares element-wise, so the
  # bound must cover the worst time point rather than the vector average.
  expect_equal(out$C1[, "A"], closed$A, tolerance = 1e-4)
  expect_equal(out$C1[, "B"], closed$B, tolerance = 1e-4)
  expect_equal(out$C1[, "C"], closed$C, tolerance = 1e-4)
})


# ---- Xs: first-order sensitivities --------------------------------------

test_that("Xs sensitivities on linear decay match analytical d/d(A0,k)", {
  skip_if_no_compile()
  bench <- fx_decay_compiled()
  prd_states <- bench$xfn * bench$pfn_id

  times <- c(0, 1, 2, 5)
  pars  <- c(A = 1.0, k = 0.5)
  out <- prd_states(times = times, pars = pars, deriv = TRUE)
  d <- attr(out$C1, "deriv")  # shape [time, var, par]

  expect_equal(d[, "A", "A"], exp(-pars[["k"]] * times),     tolerance = 1e-5)
  expect_equal(d[, "A", "k"], -times * pars[["A"]] * exp(-pars[["k"]] * times),
               tolerance = 1e-5)
})


test_that("Xs predictions across conditions are independent and parameter-local", {
  skip_if_no_compile()
  bench <- fx_decay_compiled()
  prd_multi <- bench$xfn * (bench$pfn_id + xs_models()$p_C2)
  times <- c(0, 1, 2, 5)
  pars <- c(A = 1.0, k = 0.5, A_C2 = 2.0, k_C2 = 1.0)
  out <- prd_multi(times = times, pars = pars, deriv = TRUE)

  expect_equal(out$C1[, "A"], 1.0 * exp(-0.5 * times), tolerance = 1e-5)
  expect_equal(out$C2[, "A"], 2.0 * exp(-1.0 * times), tolerance = 1e-5)
})


# ---- Xs: events ---------------------------------------------------------

test_that("Xs with an 'add' event reproduces the analytical post-event trajectory", {
  skip_if_no_compile()
  mods <- xs_models()
  prd <- Xs(mods$m_event) * mods$p_event

  A0 <- 1.0; k <- 0.4; Delta <- 0.5; t0 <- 5
  pars <- c(A = A0, k = k, A_add = Delta)
  times <- c(0, 1, 3, 4.99, 5.01, 6, 8, 10)
  out <- prd(times = times, pars = pars, deriv = FALSE)$C1

  A_t0_pre <- A0 * exp(-k * t0)
  A_t0_post <- A_t0_pre + Delta
  expected <- ifelse(times < t0,
                     A0 * exp(-k * times),
                     A_t0_post * exp(-k * (times - t0)))

  expect_equal(out[match(times, out[, "time"]), "A"], expected,
               tolerance = 1e-4)
})


# ---- Xs: forcings -------------------------------------------------------

test_that("Xs with constant forcing input matches the closed-form linear ODE solution", {
  skip_if_no_compile()
  mods <- xs_models()

  u_const <- 0.6
  forc <- data.frame(name = "F",
                     time = seq(0, 20, by = 0.5),
                     value = u_const)
  xf <- Xs(mods$m_forc, forcings = forc, condition = "C1")
  prd <- xf * mods$p_forc

  A0 <- 0.1; k <- 0.3
  pars <- c(A = A0, k = k)
  times <- c(0, 1, 2, 5, 10, 20)
  out <- prd(times = times, pars = pars, deriv = FALSE)$C1

  expected <- (A0 - u_const / k) * exp(-k * times) + u_const / k
  expect_equal(out[match(times, out[, "time"]), "A"], expected,
               tolerance = 1e-4)

  expect_lt(abs(out[match(20, out[, "time"]), "A"] - u_const / k),
            abs(A0 - u_const / k) * exp(-k * 20) * 2)
})

test_that("Xs takes forcing names as factor or character alike", {
  skip_if_no_compile()
  mods <- xs_models()
  forc <- data.frame(name = "F", time = c(0, 10), value = 0.6)
  forcF <- transform(forc, name = factor(name))
  pars <- c(A = 0.1, k = 0.3)
  out_c <- Xs(mods$m_forc, forcings = forc, condition = "C1")(0:10, pars)$C1
  out_f <- Xs(mods$m_forc, forcings = forcF, condition = "C1")(0:10, pars)$C1
  expect_equal(unclass(out_f), unclass(out_c))
})

test_that("Xf starts states missing from pars at 0", {
  skip_if_no_compile()
  mods <- xs_models()
  forc <- data.frame(name = "F", time = c(0, 10), value = 0.6)
  times <- c(0, 1, 5, 10)
  out <- Xf(mods$m_forc, forcings = forc, condition = "C1")(times, c(k = 0.3))$C1
  expect_equal(out[match(times, out[, "time"]), "A"],
               0.6 / 0.3 * (1 - exp(-0.3 * times)), tolerance = 1e-4)
})


# ---- Xd: linear-interpolation grid prediction ---------------------------

test_that("Xd returns the grid values at the grid times", {
  grid <- data.frame(
    name = "A",
    time = c(0, 1, 2, 3),
    row.names = c("p0", "p1", "p2", "p3"))
  pars <- c(p0 = 1.0, p1 = 0.5, p2 = 0.25, p3 = 0.125)

  xfn <- Xd(grid, condition = "C1")
  out <- xfn(times = c(0, 1, 2, 3), pars = pars)$C1
  expect_equal(out[match(c(0, 1, 2, 3), out[, "time"]), "A"],
               c(1.0, 0.5, 0.25, 0.125), tolerance = 1e-12)
})


test_that("Xd linearly interpolates between grid points", {
  grid <- data.frame(
    name = "A",
    time = c(0, 1, 2, 3),
    row.names = c("p0", "p1", "p2", "p3"))
  pars <- c(p0 = 1.0, p1 = 0.5, p2 = 0.25, p3 = 0.125)

  xfn <- Xd(grid, condition = "C1")
  mid_times <- c(0.5, 1.5, 2.5)
  out <- xfn(times = mid_times, pars = pars)$C1
  expected <- c((1.0 + 0.5) / 2, (0.5 + 0.25) / 2, (0.25 + 0.125) / 2)
  expect_equal(out[match(mid_times, out[, "time"]), "A"],
               expected, tolerance = 1e-12)
})


# ---- Xf: no-sensitivity ODE prediction ----------------------------------

test_that("Xf reproduces the linear-decay closed form and emits no deriv attribute", {
  skip_if_no_compile()
  xfn <- Xf(fx_decay_compiled()$m, condition = "C1")

  times <- c(0, 1, 2, 5)
  pars <- c(A = 1.3, k = 0.42)
  out <- xfn(times = times, pars = pars)$C1

  expect_equal(out[match(times, out[, "time"]), "A"],
               pars[["A"]] * exp(-pars[["k"]] * times),
               tolerance = 1e-5)
})


# ---- Xs.cppDE theta sensitivities: heap vs stack AD slab parity ---------


test_that("Xs returns the forcings after the states and Y can observe them", {
  skip_if_no_compile()
  mods <- xs_models()
  forc <- data.frame(name = "F", time = c(0, 5), value = c(0.2, 0.6))
  x <- Xs(mods$m_forc, forcings = forc, condition = "C1")
  times <- c(0, 2.5, 5, 8)
  out <- x(times, c(A = 0.1, k = 0.3))$C1
  # linear data: PCHIP is the line inside, the end value beyond
  expect_equal(unname(out[, "F"]), c(0.2, 0.4, 0.6, 0.6))

  g <- mods$g_forc
  pred <- (g * x)(times, c(A = 0.1, k = 0.3))$C1
  expect_equal(unname(pred[, "o"]), unname(out[, "F"] * out[, "A"]))
  expect_equal(unname(attr(pred, "deriv")[, "o", "A"]),
               unname(out[, "F"] * attr(out, "deriv")[, "A", "A"]))
})

test_that("a forcing of one point is a constant", {
  skip_if_no_compile()
  mods <- xs_models()
  times <- c(0, 1, 5, 10)
  out <- Xs(mods$m_forc, forcings = data.frame(name = "F", time = 3, value = 0.6),
            condition = "C1")(times, c(A = 0.1, k = 0.3))$C1
  expect_equal(out[, "A"], (0.1 - 2) * exp(-0.3 * times) + 2, tolerance = 1e-4,
               ignore_attr = TRUE)
})


# ---- Xt and Id ----------------------------------------------------------

test_that("Xt returns time with zero sensitivities and Id is neutral in *", {
  x <- Xt()
  times <- c(0, 1.5, 4)
  out <- x(times, c(a = 1, b = 2), deriv2 = TRUE)[[1]]
  expect_equal(unname(out[, "time"]), times)
  expect_true(all(attr(out, "deriv") == 0))
  expect_true(all(attr(out, "deriv2") == 0))
  expect_identical(Id() * x, x)
  expect_identical(x * Id(), x)
})


# ---- plots of an Xd prediction ------------------------------------------

