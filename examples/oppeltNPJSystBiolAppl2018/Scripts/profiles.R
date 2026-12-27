# Profile likelihood of every parameter of the full model, at the best fit of fit.R. Saves
# Results/profiles.rds, which plots.R, refit.R and variants.R read.

# model.R, unless it ran in this session
if (!exists("obj")) source("Models/model.R")

## ---- refit
# the best fit of the multistart, refitted to the tolerances of the profiles
refit <- trust(obj, as.parvec(readRDS("Results/fits.rds")), fixed = gauge, rinit = 0.1, rmax = 10,
               iterlim = 1000, tolControl = tolerances)

## ---- profileprior
# the profiles replace the prior of model.R by one of standard deviation 20 at the refit, so that
# the data term shapes them; they start at the optimum of that objective, one fit from the refit
objProfile <- normL2(data, prd, e) + constraintL2(refit$argument, sigma = 20) + stability
fitProfile <- trust(objProfile, refit$argument, fixed = gauge, rinit = 0.1, rmax = 10,
                    iterlim = 1000, tolControl = tolerances)
best <- fitProfile$argument

## ---- profiles
# the profiles integrated, every step re-optimized, each side until the data term has risen by the
# threshold or the parameter has moved by 7 on the natural log scale, the settings of refit.R.
# helix.R runs one profile per array task.
limits <- c(lower = -7, upper = 7)
profiles <- profile(objProfile, best, names(best), fixed = gauge, limits = limits,
                    stepControl = list(stop = "data"), algoControl = list(reoptimize = TRUE),
                    optControl = list(iterlim = 100, tolControl = tolerances),
                    cores = getOption("dMod2.cores"))

## ---- profilessave
dir.create("Results", showWarnings = FALSE)
# the md5 of the files the result is computed from, which the guide checks on reading
sources <- c("Models/model.R", "Scripts/profiles.R", "Data/oppelt2018.csv", "Results/fits.rds")
saved <- list(refit = refit, fitProfile = fitProfile, profiles = profiles)
attr(saved, "stamp") <- list(md5 = tools::md5sum(sources), dMod2 = packageVersion("dMod2"))
saveRDS(saved, "Results/profiles.rds")
