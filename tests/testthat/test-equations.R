# Equation lists, equation vectors and their linear algebra, without compiled code.

.eqChain <- function() {
  eqnlist() |>
    addReaction("A", "B", "k1*A", "r1") |>
    addReaction("B", "C", "k2*B", "r2") |>
    addReaction("C", "D", "k3*C", "r3")
}

test_that("addReaction reads numeric coefficients of any form", {
  f <- eqnlist() |>
    addReaction("3/2*A", "B", "k*A") |>
    addReaction("(2)*A + C", "2*3*D", "k*A*C")
  expect_equal(unname(f$smatrix[1, "A"]), -1.5)
  expect_equal(unname(f$smatrix[2, c("A", "C", "D")]), c(-2, -1, 6))
  expect_error(addReaction(eqnlist(), "A*k", "B", "k*A"), "coefficient")
})

test_that("getReactions writes coefficients as they are", {
  f <- eqnlist() |> addReaction("11*A", "0.1*B", "k*A") |> addReaction("2.1*C", "21*D", "k2*C")
  r <- getReactions(f)
  expect_equal(r$Educt, c("11*A", "2.1*C"))
  expect_equal(r$Product, c("0.1*B", "21*D"))
  expect_equal(subset(f, grepl("k2", Rate))$rates, "k2*C")
})

test_that("subset of an eqnlist matches %in% on ordinary vectors as base R does", {
  f <- .eqChain()
  expect_equal(subset(f, Description %in% "r3")$description, "r3")
  expect_equal(subset(f, Description %in% c("r2", "r3"))$description, c("r2", "r3"))
  expect_equal(subset(f, "B" %in% Educt)$description, "r2")
})

test_that("subset of an eqnlist keeps a state that a kept reaction has as catalyst", {
  f <- eqnlist() |>
    addReaction("L", "L + R", "k1 * L", "activation") |>
    addReaction("R", "", "k2 * R", "decay") |>
    addReaction("A", "B", "k3 * R * A", "conversion")
  s <- subset(f, Description != "conversion")
  expect_equal(s$states, c("L", "R"))
  expect_equal(s$smatrix, f$smatrix[1:2, c("L", "R")])
})

test_that("conserved quantities have no rounding residues", {
  S <- matrix(c(0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, -2, 0, 0, 0, 1, 0, 0, 0,
                1, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0, -1, 1, 0, -2, 0, 0, 0, -1, 0, -1, 0, 0, 0, 0, 0,
                0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 3,
                0, 0), 8, 10, dimnames = list(NULL, paste0("X", 1:10)))
  Z <- dMod2:::.nullZ(S)
  expect_false(any(Z != 0 & abs(Z) < 1e-10))
  expect_equal(max(abs(S %*% Z)), 0)
  cq <- unlist(conservedQuantities(eqnlist(S, rates = paste0("k", 1:8), description = paste0("r", 1:8))))
  expect_false(any(grepl("e-1", cq)))
})

test_that("reactions need a species and states cannot be named Rate or Description", {
  expect_error(addReaction(eqnlist(), "Rate", "B", "k*Rate"), "Rate")
})

test_that("compartments or compartmentOf alone set the layout", {
  S <- matrix(c(-1, 1), 1, 2)
  e <- eqnlist(S, c("A", "B"), "k*A", compartments = list(cyt = "Vc"),
               reactionCompartment = "cyt")
  expect_setequal(names(e$compartments), c("cyt", "defaultComp"))
  expect_equal(unname(e$compartmentOf), c("defaultComp", "defaultComp"))
  expect_error(eqnlist(S, c("A", "B"), "k*A", compartmentOf = c(A = "cyt", B = "nuc")),
               "undefined compartments")
})

test_that("c() keeps the layout of an eqnlist without reactions and custom totals", {
  decl <- assignCompartment(eqnlist(), A = "cyt", volume = "Vc")
  r <- addReaction(eqnlist(), "A", "B", "k*A")
  expect_warning(both <- c(decl, r), "the layout wins")
  expect_equal(both$compartmentOf[["A"]], "cyt")
  f <- customTotals(addReaction(eqnlist(), "A", "B", "k1*A"), list(tot = "A + B"))
  g <- addReaction(eqnlist(), "C", "D", "k2*C")
  expect_true("tot" %in% names(conservedQuantities(c(f, g))))
})

test_that("log10Transform keeps names that sympy knows as constants", {
  skip_if_not_installed("reticulate")
  expect_match(log10Transform(eqnvec(x = "-E^2*x"))[["x_l10"]], "E")
  expect_match(log10Transform(eqnvec(x = "I^2*x"))[["x_l10"]], "I")
})

test_that("log10Transform takes a subset of the states, the others read them back", {
  f <- eqnvec(A = "-k1*A + k2*B", B = "k1*A - k2*B")
  sub <- log10Transform(f, states = "A", simplify = FALSE)
  expect_identical(names(sub), c("A_l10", "B"))
  at <- list(A_l10 = log10(2), B = 3, k1 = 0.5, k2 = 0.25)
  expect_equal(eval(parse(text = sub[["A_l10"]]), at), (-0.5 * 2 + 0.25 * 3) / (2 * log(10)))
  expect_equal(eval(parse(text = sub[["B"]]), at), 0.5 * 2 - 0.25 * 3)
  expect_error(log10Transform(f, states = "C"), "C not among")
})

