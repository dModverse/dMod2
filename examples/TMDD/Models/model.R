#
# The full TMDD model of an antibody binding a membrane-bound target, with a peripheral compartment:
# free drug binds the target, the complex dissociates or is internalized, the target is
# synthesized and degraded. The true parameters are the nominal ones of a fully human
# antibody and the membrane-bound target in Gibiansky and Gibiansky (2010), Table 1. No free TMDD
# data set exists, so the project simulates one: five intravenous doses, 45 subjects, eight
# samples each, free drug above a limit of quantification of 0.1 nmol/L.
#
# Working directory: the project root.

library(dMod2)
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
dm <- c("forward", "reverse", "forward-forward", "forward-reverse")

# Reactions ----
#
# Concentrations in nmol/L, time in days; the rates of distribution and linear elimination are
# fluxes in nmol per day in a frame of volume 1, binding and turnover concentration rates in the
# central compartment.
net <- eqnlist() |>
  assignCompartment(C = "central", volume = "V") |>
  assignCompartment(Cp = "peripheral", volume = "Vp") |>
  assignCompartment(R = "central") |>
  assignCompartment(RC = "central") |>
  setCompartmentVolume(unit = "1") |>
  addReaction("C", "", "CL * C", "elimination", rateCompartment = "unit") |>
  addReaction("C", "Cp", "Q * C", "distribution", rateCompartment = "unit") |>
  addReaction("Cp", "C", "Q * Cp", "redistribution", rateCompartment = "unit") |>
  addReaction("C + R", "RC", "kon * C * R", "binding") |>
  addReaction("RC", "C + R", "koff * RC", "dissociation") |>
  addReaction("RC", "", "kint * RC", "internalization") |>
  addReaction("", "R", "ksyn", "synthesis", compartment = "central") |>
  addReaction("R", "", "kdeg * R", "degradation")
net

# The target before the dose is at the steady state of the drug-free system, R = ksyn / kdeg;
# with R0 as parameter the synthesis is kdeg R0.
steady <- steadyStates(eqnlist() |> addReaction("", "R", "ksyn", "synthesis") |>
                         addReaction("R", "", "kdeg * R", "degradation"))
steady
parameters <- c("CL", "V", "Q", "Vp", "kon", "koff", "kint", "kdeg", "R0")

# Design ----
#
# Five dose groups of 9 subjects, samples from one hour to eight weeks; clearance, central volume
# and target level vary between subjects with 20% CV, the readings with 15% on the log scale.
truth <- log(c(CL = 0.3, V = 3, Q = 0.2, Vp = 3, kon = 5, koff = 0.25, kint = 15, kdeg = 15, R0 = 0.1))
omega <- sqrt(log(1 + 0.2^2))
sigma <- sqrt(log(1 + 0.15^2))
doses <- c(10, 30, 100, 300, 1000)
times <- c(1 / 24, 1, 3, 7, 14, 21, 35, 56)
lloq <- 0.1
subjects <- sprintf("S%02d", 1:45)
table <- data.frame(ID = subjects, dose = rep(doses, each = 9), row.names = subjects)

# Prediction ----
#
# The free drug in log10 coordinates, C = 10^C_l10: it stays positive where binding takes it far
# below the absolute tolerance of the solver, and log(C) is linear in the state.
ode <- log10Transform(as.eqnvec(net), states = "C")
ode
# solver tolerances 1e-10: at the defaults the solver error moves -2 log L by about 1e-4, more than
# FOCEI resolves
x <- Xs(odemodel(ode, modelname = "tmdd", compile = FALSE, derivMode = dm),
        options = list(atol = 1e-10, rtol = 1e-10))
g <- Y(c(lcp = "log(10) * C_l10"), x, modelname = "tmdd_g", compile = FALSE, derivMode = dm)
e <- Y(c(lcp = "sigma"), g, attachInput = FALSE, modelname = "tmdd_e", compile = FALSE, derivMode = dm)
trafo <- branch(define(NULL, "x <- x", x = c("CL", "V", "Q", "Vp", "kon", "koff", "kint", "ksyn", "kdeg",
                                             "C_l10", "Cp", "R", "RC", "sigma")), table = table)
trafo <- insert(trafo, "x <- y", x = c("C_l10", "Cp", "RC"), y = c("log10(dose / V)", "0", "0"))
trafo <- insert(trafo, paste("R <-", steady[["R"]]))
trafo <- insert(trafo, "ksyn <- kdeg * R0")
trafo <- insert(trafo, "dose <- d", d = dose)
trafo <- insert(trafo, "x <- exp(x)", x = c(parameters, "sigma"))
trafo <- insert(trafo, CL + V + R0 ~ 1 + (1 | ID))
p <- P(trafo, method = "explicit", modelname = "tmdd_p", compile = FALSE, derivMode = dm)
compile(x, g, e, p, output = "tmdd_all")
random <- randomEffects(p)

# Data ----
#
# The seed gives a typical draw: the share of censored readings is the median of seeds 1 to 50.
simulateData <- function(seed) {
  set.seed(seed)
  eta <- matrix(rnorm(45 * 3, 0, omega), 45, dimnames = list(subjects, c("CL", "V", "R0")))
  pars <- c(truth, sigma = log(sigma),
            setNames(as.vector(eta), paste0("eta_", rep(colnames(eta), each = 45), "_", subjects)))
  pred <- (g * x * p)(times = times, pars = pars, deriv = FALSE)
  do.call(rbind, lapply(subjects, function(s) {
    v <- pred[[s]][match(times, pred[[s]][, "time"]), "lcp"] + rnorm(length(times), 0, sigma)
    data.frame(name = "lcp", time = times, value = pmax(v, log(lloq)), sigma = NA_real_, lloq = log(lloq),
               condition = s, ID = s, dose = table[s, "dose"])
  }))
}
censored <- vapply(1:50, function(s) mean(simulateData(s)$value <= log(lloq)), 0)
seed <- which.min(abs(censored - stats::median(censored)))
c(seed = seed, censored = censored[seed], median = stats::median(censored))
sim <- simulateData(seed)
data <- as.datalist(sim, splitBy = "condition", keepCovariates = c("ID", "dose"))

# Objective ----
#
# Second derivatives forward over forward; quadrature up to level 5. The true parameters with the
# typical values, sigma and the standard deviations of the random effects are the reference `init`.
obj <- normL2(data, g * x * p, errmodel = e)
ctrl <- list(derivMode = "forward-forward", quadrature = list(maxLevel = 5))
init <- c(truth, sigma = log(sigma), omega_CL_CL = log(omega), omega_V_V = log(omega), omega_R0_R0 = log(omega))
