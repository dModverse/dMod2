# The wrapper around symident: argument and field names, the model specification,
# the objects. The analysis itself is tested in symident.

test_that("the specification holds reactions, totals, conditions and events", {
  r <- eqnlist() |>
    addReaction("A", "B", "k1 * A") |>
    addReaction("B", "A", "k2 * B") |>
    customTotals(list(totC = "A+B"))
  ev <- addEvent(eventlist(), var = "A", time = 0, value = "dose", method = "replace")
  cd <- data.frame(dose = c(0.1, NA), row.names = c("lo", "hi"))
  s <- dMod2:::.symSpec(r, eqnvec(y = "s*A"), NULL, cd, ev)
  expect_identical(unlist(s$reactions$species), c("A", "B"))
  expect_identical(s$g, list(y = "s*A"))
  expect_identical(unlist(s$conditions$rows), c("lo", "hi"))
  expect_identical(s$conditions$cols$dose, list("0.1", NA_real_))
  expect_identical(unclass(s$reactions$smatrix[[1]]), c("-1", "1"))
  expect_identical(s$events[[1]][c("var", "time", "value", "method")],
                   list(var = "A", time = "0", value = "dose", method = "replace"))
})

skip_if_not_installed("reticulate")
skip_if_not_installed("jsonlite")
skip_if_not(reticulate::py_module_available("symident"), "symident not available")

f_ab <- eqnvec(A = "-k1*A + k2*B", B = "k1*A - k2*B")

test_that("a scaling and a general direction, with the result object", {
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), reconstruct = TRUE, verbose = FALSE)
  expect_false(r$identifiable)
  expect_identical(c(r$rank, r$dim), c(3L, 5L))
  expect_identical(vapply(r$symmetries, `[[`, "", "kind"), c("scaling", "curved"))
  expect_identical(vapply(r$symmetries, function(s) is.null(s$weights), NA), c(FALSE, TRUE))
  expect_identical(unclass(r$symmetries[[1]]$generator), c(A = "A", B = "B", s = "-s"))
  expect_identical(vapply(r$symmetries, `[[`, "", "level"), c("exact", "exact"))
  expect_identical(r$info$rankStatus$status, "proven")
})

test_that("symmetryDetection takes an unknown input", {
  r <- symmetryDetection(eqnvec(L = "-(c*T + L)/tau"), eqnvec(y = "L"), unknownInputs = "T",
                         reconstruct = TRUE, verbose = FALSE)
  expect_identical(c(r$rank, r$dim), c(1L, 3L))
})

test_that("an identifiable model, and conditions that fix a scale", {
  r <- symmetryDetection(eqnvec(x = "-k*x"), eqnvec(y = "x"), verbose = FALSE)
  expect_true(r$identifiable)
  expect_length(r$symmetries, 0L)
  r <- symmetryDetection(eqnvec(x = "-k*x"), eqnvec(y = "s*x"), verbose = FALSE)
  expect_false(r$identifiable)
  dose <- addEvent(eventlist(), var = "x", time = 0, value = "dose", method = "replace")
  r <- symmetryDetection(eqnvec(x = "b - a*x"), eqnvec(y = "s*x"), events = dose,
                         conditions = data.frame(dose = 2, row.names = "stim"),
                         verbose = FALSE)
  expect_true(r$identifiable)
})

test_that("events split the time line and equilibrate starts at rest", {
  f <- eqnvec(R = "kpr - kdg*R + kon*u*R", u = "0")
  ev <- addEvent(eventlist(), var = "u", time = 0, value = "init_u", method = "replace") |>
    addEvent(var = "u", time = 60, value = "0", method = "replace")
  r <- symmetryDetection(f, eqnvec(y = "scale*R"), equilibrate = TRUE, events = ev,
                         conditions = data.frame(init_u = 1, row.names = "Ctrl"),
                         forcings = "u", verbose = FALSE)
  expect_identical(r$info$segments, 2L)
})

test_that("the gap order is raised to the rank bound, else the rank is a lower bound", {
  f <- eqnvec(x = "u*w - k*x", w = "c*(1 - u)*v", v = "1 - u", u = "0")
  ev <- addEvent(eventlist(), var = "u", time = 0, value = "0", method = "replace") |>
    addEvent(var = "u", time = 1, value = "1", method = "replace")
  tr <- eqnvec(w = "0", v = "0", u = "0")
  r <- symmetryDetection(f, eqnvec(y = "x"), trafo = tr, events = ev, verbose = FALSE)
  expect_true(r$identifiable)
  expect_true(r$info$gapCertified)
  cap <- reconstControl(gapOrderCap = 1L)
  r <- symmetryDetection(f, eqnvec(y = "x"), trafo = tr, events = ev, reconstruct = TRUE,
                         verify = FALSE, control = cap, verbose = FALSE)
  expect_false(r$info$gapCertified)
  expect_identical(r$info$rankStatus$status, "lower bound")
  expect_false(r$identifiable)
  expect_warning(r <- symmetryDetection(f, eqnvec(y = "x"), trafo = tr, events = ev, reconstruct = TRUE,
                                        control = cap, verbose = FALSE),
                 "still grows")
  expect_identical(r$info$verification$method, "gap guard")
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), reconstruct = TRUE, verbose = FALSE)
})

test_that("regimes name the regimes an experiment visits", {
  r <- symmetryDetection(eqnvec(x = "piecewise(-k1*x, x > c, -k2*x)"), eqnvec(y = "x"),
                         trafo = eqnvec(x = "2"), regimes = "x > c", verbose = FALSE)
  expect_true(all(c("c", "k2") %in% unlist(lapply(r$symmetries, `[[`, "support"))))
})

test_that("scalings only, the gauge and the control settings", {
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), scalingsOnly = TRUE, verbose = FALSE)
  expect_identical(r$identifiable, NA)
  expect_true(all(vapply(r$symmetries, `[[`, "", "kind") == "scaling"))
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), gaugePreference = NULL,
                         control = reconstControl(degreeCap = 3L),
                         verbose = FALSE)
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), reconstruct = TRUE,
                         control = reconstControl(degreeCapMax = 6L, seed = 2L), verbose = FALSE)
})

test_that("the reduction removes the directions and reports the reparametrization", {
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), reconstruct = TRUE, verbose = FALSE)
  red <- symmetryReduction(r, reportZeroCompatibility = TRUE)
  expect_identical(red$removed, vapply(red$blocks, function(b) b$labels, ""))
  expect_length(red$remaining, 0L)
  expect_identical(red$partial, character(0))
  expect_identical(unname(unclass(red$trafo)["A"]), "1")
  fx <- symmetryReduction(r, fixed = "s")
  expect_identical(unname(unclass(fx$trafo)["s"]), "s")
  expect_true(red$level %in% c("exact", "open"))
  expect_true(all(vapply(red$blocks, function(b) length(b$unproven) == 0L || red$level == "open", TRUE)))
  expect_true(all(vapply(red$blocks, function(b) b$generatorLevel, "") == "exact"))
  expect_true(red$checks$pins && red$checks$invariants)
  expect_true(red$checks$loop$ok)
  expect_identical(red$checks$loop$rankStatus, "proven")
})

test_that("the reduction takes the declared positive coordinates of the detection", {
  pos <- c("k", "e", "s", "a")
  r <- symmetryDetection(eqnvec(x = "-k*x", z = "a*x - e*z"), eqnvec(y = "s*z"), positive = pos,
                         reconstruct = TRUE, verbose = FALSE)
  expect_identical(as.character(unlist(symmetryReduction(r)$assumptions$domain)), pos)
  expect_true(isTRUE(symmetryReduction(r, positive = TRUE)$assumptions$domain))
})

test_that("the reduction warns for open directions and refuses them with allowOpen = FALSE", {
  r <- symmetryDetection(f_ab, eqnvec(y = "s*A"), verbose = FALSE)
  expect_error(symmetryReduction(r, allowOpen = FALSE), "no closed form")
  red <- suppressWarnings(symmetryReduction(r))
  expect_identical(red$removed, "X\u2081")
  expect_identical(red$remaining, "X\u2082")
})

test_that("discrete symmetries with a known input, kept by the reduction, and of a reduced model", {
  skip_if(inherits(try(reticulate::import("symident.sym.msolve")$`_msolve_binary`(), silent = TRUE), "try-error"),
          "msolve not available")
  f <- eqnvec(x1 = "-(k21 + k01)*x1 + k12*x2 + u", x2 = "k21*x1 - k12*x2")
  r <- symmetryDetection(f, eqnvec(y = "x2"), knownInputs = "u", mode = "global",
                         globalOptions = list(points = 2, msolveTerms = 1e5))
  expect_true(r$identifiable)
  expect_length(r$discreteSymmetries, 1L)
  s <- r$discreteSymmetries[[1]]
  expect_identical(unclass(s$map[c("k01", "k12")]), c(k01 = "k12", k12 = "k01"))
  expect_identical(s$level, "exact")
  expect_setequal(s$changes, c("x1", "k01", "k12"))
  expect_identical(r$info$discrete$fundamentalDomain, "k01 < k12")
  expect_true(r$info$discrete$countFinal)
  expect_true(r$info$discrete$certificate$level %in% c("exact", "verified", "checked"))
  red <- symmetryReduction(r)
  expect_length(red$discrete$symmetries, 1L)
  expect_identical(red$discrete$fundamentalDomain, "k01 < k12")
  # a model with a scaling is reduced first, the maps in the reduced coordinates
  g <- eqnvec(m = "ktx - dm*m", p = "ktl*m - dp*p")
  r2 <- discreteSymmetries(symmetryDetection(g, eqnvec(y = "p"), reconstruct = TRUE), points = 2,
                           memory = 4, msolveWork = 1e9)
  expect_false(r2$identifiable)
  expect_setequal(r2$discreteSymmetries[[1]]$changes, c("m", "dm", "dp"))
})
