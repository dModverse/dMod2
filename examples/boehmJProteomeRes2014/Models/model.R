# STAT5 dimerization after Epo stimulation (Boehm et al. 2014, J Proteome Res 13:5685): reactions,
# observables with an error model, parametrization, data and objective. The other scripts of this
# project start with source("Models/model.R").

library(dMod2)
library(ggplot2)

# generated sources and shared objects in wd/, reused when nothing changed
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
cores <- detectFreeCores()


# Reactions ----
# BaF3-EpoR cells respond to erythropoietin: STAT5A and STAT5B are phosphorylated, form the
# dimers ApA, ApB and BpB, move into the nucleus and return. The Epo stimulus decays and enters
# the rates in closed form, so `time` appears in a rate. Nuclear species get their compartment
# before the reactions that produce them.
epo <- "1.25e-7*exp(-Epo_degradation_BaF3*time)"

reactions <- eqnlist() |>
  assignCompartment(nucpApA = "nuc", nucpApB = "nuc", nucpBpB = "nuc", volume = "0.45") |>
  addReaction("2*STAT5A", "pApA", paste0("k_phos*", epo, "*STAT5A^2"),
              "STAT5A-STAT5A phosphorylation", compartment = "cyt") |>
  addReaction("STAT5A + STAT5B", "pApB", paste0("k_phos*", epo, "*STAT5A*STAT5B"),
              "STAT5A-STAT5B phosphorylation", compartment = "cyt") |>
  addReaction("2*STAT5B", "pBpB", paste0("k_phos*", epo, "*STAT5B^2"),
              "STAT5B-STAT5B phosphorylation", compartment = "cyt") |>
  addReaction("pApA", "nucpApA", "k_imp_homo*pApA", "pApA import", compartment = "cyt") |>
  addReaction("pApB", "nucpApB", "k_imp_hetero*pApB", "pApB import", compartment = "cyt") |>
  addReaction("pBpB", "nucpBpB", "k_imp_homo*pBpB", "pBpB import", compartment = "cyt") |>
  addReaction("nucpApA", "2*STAT5A", "k_exp_homo*nucpApA", "pApA export", compartment = "nuc") |>
  addReaction("nucpApB", "STAT5A + STAT5B", "k_exp_hetero*nucpApB", "pApB export", compartment = "nuc") |>
  addReaction("nucpBpB", "2*STAT5B", "k_exp_homo*nucpBpB", "pBpB export", compartment = "nuc") |>
  setCompartmentVolume(cyt = "1.4")

# The volumes enter the right-hand side as the ratios that convert a flux from the compartment
# it is written in into that of the species it changes.
as.eqnvec(reactions)


# Observables ----
# Only relative quantities were measured, mixed by the isotope ratio specC17. The error model
# has one standard deviation per observable, estimated with the rest.
# The integration tolerances keep the error of the objective below the convergence tolerances of
# trust(); at rtol = 1e-6 it is about 1e-4, and most fits at the optimum end unconverged.
myOptions <- list(atol = 1e-10, rtol = 1e-8, maxattempts = 100L, maxsteps = 1e6)

model <- odemodel(reactions, modelname = "boehm_ode", compile = FALSE)
x <- Xs(model, options = myOptions)

observables <- eqnvec(
  pSTAT5A_rel = "(100*pApB + 200*pApA*specC17)/(pApB + STAT5A*specC17 + 2*pApA*specC17)",
  pSTAT5B_rel = "-(100*pApB - 200*pBpB*(specC17 - 1))/((STAT5B*(specC17 - 1) - pApB) + 2*pBpB*(specC17 - 1))",
  rSTAT5A_rel = "(100*pApB + 100*STAT5A*specC17 + 200*pApA*specC17)/(2*pApB + STAT5A*specC17 + 2*pApA*specC17 - STAT5B*(specC17 - 1) - 2*pBpB*(specC17 - 1))"
)
errors <- eqnvec(
  pSTAT5A_rel = "sd_pSTAT5A_rel",
  pSTAT5B_rel = "sd_pSTAT5B_rel",
  rSTAT5A_rel = "sd_rSTAT5A_rel"
)

g <- Y(observables, x, modelname = "boehm_obs", compile = FALSE)
e <- Y(errors, g, modelname = "boehm_err", compile = FALSE)


# Parametrization ----
# Initial dimers are zero, the STAT5 pool is split by the measured ratio, and the nine estimated
# parameters are on log10.
innerpars <- getParameters(model, g, e)
estimated <- c("Epo_degradation_BaF3", "k_exp_hetero", "k_exp_homo", "k_imp_hetero",
               "k_imp_homo", "k_phos", "sd_pSTAT5A_rel", "sd_pSTAT5B_rel", "sd_rSTAT5A_rel")

p <- eqnvec() |>
  define("x <- x", x = innerpars) |>
  define("x <- 0", x = c("pApA", "pApB", "pBpB", "nucpApA", "nucpApB", "nucpBpB")) |>
  insert("STAT5A <- 207.6*ratio") |>
  insert("STAT5B <- 207.6 - 207.6*ratio") |>
  insert("ratio <- 0.693") |>
  insert("specC17 <- 0.107") |>
  insert("x <- exp10(x)", x = estimated) |>
  P(modelname = "boehm_trafo", condition = "Boehm2014", compile = FALSE)

# One call compiles ODE, sensitivities, observation, error model and parametrization into one
# shared object.
compile(g, x, p, e, output = "boehm", cores = cores)
prd       <- g*x*p
outerpars <- getParameters(prd)


# Data and objective ----
# Two directions are practically non-identifiable, so a weak prior keeps the dynamic parameters
# finite. It stays off the standard deviations, whose REML estimate in fit.R solves the
# stationarity condition of the data term alone.
data(boehm)
data <- as.datalist(boehm)
plot(data)

pouter <- structure(rep(-1, length(outerpars)), names = outerpars)
dyn    <- setdiff(outerpars, grep("^sd_", outerpars, value = TRUE))
obj    <- normL2(data, prd, e) + constraintL2(pouter[dyn], sigma = 4)
