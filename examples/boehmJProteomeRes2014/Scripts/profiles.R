# Profile likelihoods at the best fit of fit.R. Saves Results/profiles.rds, which plots.R reads.

if (!exists("obj")) source("Models/model.R")
fitted  <- readRDS("Results/fits.rds")
best    <- as.parvec(fitted$fits)
remlfit <- fitted$reml


# Thresholds ----
# profileThreshold() gives the threshold for profile() and plotProfile(); confint() computes the
# same one from `method`, `n` and `p`. `method = "F"` calibrates it for the finite sample, with
# the effective rank of the REML fit as the number of mean parameters.
nd     <- sum(vapply(data, nrow, 0L))
thr_95 <- profileThreshold(0.95, method = "F", n = nd, p = remlfit$rank)


# Profiles ----
# A profile reoptimizes every other parameter while one is held away from the optimum (Raue et
# al. 2009). The intervals are taken on the data term; the prior only keeps the fit finite.
profiles <- profile(
  obj, best, whichPar = names(best), limits = c(lower = -5, upper = 5),
  cores = cores, delta = thr_95,
  stepControl = list(atol = 1e-3, rtol = 1e-3, limit = 200, stop = "data"),
  algoControl = list(reoptimize = TRUE),
  optControl  = list(iterlim = 20))

confint(profiles, level = 0.95, val.column = "data", method = "F", n = nd, p = remlfit$rank)


# Save ----
saveRDS(profiles, "Results/profiles.rds")
