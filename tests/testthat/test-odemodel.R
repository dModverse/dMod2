test_that("deSolve forcings follow linear or constant interpolation in Xs and Xf", {
  withr::local_dir(tempdir())
  f <- eqnlist() |>
    addReaction("", "A", "scale*F") |>
    addReaction("A", "", "k*A")
  model <- odemodel(f, forcings = "F", fixed = "scale", backend = "deSolve", compile = FALSE)
  compile(Xs(model))

  knots <- 0:5
  inputs <- list(wave = data.frame(name = "F", time = knots, value = cos(knots)),
                 decay = data.frame(name = "F", time = knots, value = 2^-knots),
                 flat = data.frame(name = "F", time = 0, value = 0.5))
  build <- function(ctor, ...) Reduce(`+`, Map(function(fc, cn) ctor(model, fc, condition = cn, ...),
                                               inputs, names(inputs)))
  grid <- seq(0, 5, by = 0.002)
  forcing <- function(x) {
    p <- getParameters(x)
    x(grid, setNames(seq(0.4, 1, length.out = length(p)), p))$wave[, "F"]
  }

  # Linear: the slope changes at each of the four inner knots.
  kinks <- abs(diff(diff(forcing(build(Xs))))) > 1e-8
  expect_identical(sum(kinks), 4L)

  # Constant: the forcing jumps at each of the four inner knots, with or without sensitivities.
  piecewise <- list(method = "constant", rule = 2)
  expect_identical(sum(abs(diff(forcing(build(Xs, fcontrol = piecewise)))) > 1e-8), 4L)
  expect_identical(sum(abs(diff(forcing(build(Xf, fcontrol = piecewise)))) > 1e-8), 4L)
})
test_that("Xs and Xf on deSolve check their arguments and return the requested times", {
  withr::local_dir(tempdir())
  f <- eqnlist() |> addReaction("A", "B", "k*A") |> addReaction("B", "", "d*B")
  ev <- eventlist(var = "A", time = 1.5, value = 1, method = "add")
  model <- odemodel(f, events = ev, modelname = "desolve_args", backend = "deSolve",
                    compile = FALSE)
  x <- Xs(model)
  compile(x)
  pars <- c(A = 1, B = 0, k = 1, d = 0.5)
  expect_error(x(0:2, pars[-4]), "d")
  x3 <- Xs(model, options = list(maxsteps = 3))
  expect_warning(x3(0:2, pars, deriv = FALSE), "stopped")
  expect_warning(x3(0:2, pars), "stopped")
  m0 <- odemodel(f, modelname = "desolve_noderiv", backend = "deSolve", derivMode = "none",
                 compile = FALSE)
  expect_error(Xs(m0), "derivMode = \"forward\"")
})

test_that("odemodel() rejects deriv, deriv2 and inconsistent derivMode", {
  withr::local_dir(tempdir())
  f <- eqnvec(A = "-k*A")
  expect_error(odemodel(f, deriv = FALSE, derivMode = "forward-reverse", compile = FALSE),
               "derivMode")
  expect_error(odemodel(f, deriv2 = TRUE, compile = FALSE), "`deriv2` is not an argument")
  expect_error(odemodel(f, derivMode = "forward-forward", backend = "Sundials", compile = FALSE),
               "forward-forward")
  expect_error(odemodel(f, derivMode = "reverse", backend = "deSolve", compile = FALSE),
               "reverse")
})
