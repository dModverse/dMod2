# Profile likelihoods of the three parametrizations at their best fits from fit.R. Saves
# Results/profiles.rds, which plots.R reads.

if (!exists("obj")) source("Models/model.R")
fitted <- readRDS("Results/fits.rds")


# Free start ----
# profile() follows each profile in one of two ways: `method = "integrate"` integrates the path
# along which the other parameters stay optimal, `method = "optimize"` reoptimizes them at every
# step. Both run here.
best <- as.parvec(fitted$free)
free_integrate <- profile(obj, best, whichPar = names(best), method = "integrate",
                          cores = cores, limits = c(lower = -5, upper = 5),
                          stepControl = list(stop = "data"))
free_optimize <- profile(obj, best, whichPar = names(best), method = "optimize",
                         cores = cores, limits = c(lower = -5, upper = 5),
                         stepControl = list(stop = "data"))

# S, TCA_CELL and TCA_CANA compensate each other along their profiles
plotPaths(free_integrate, whichPar = "S")


# Steady-state start ----
bestSS <- as.parvec(fitted$steadyState)
steadyState <- profile(objSS, bestSS, whichPar = names(bestSS), method = "integrate",
                       cores = cores, limits = c(lower = -5, upper = 5),
                       stepControl = list(stop = "data"),
                       algoControl = list(reoptimize = TRUE))


# Fixed reflux ----
# the parameters with their 95% confidence intervals, on log10
fixed <- profile(objFixed, fitted$fixed, whichPar = names(fitted$fixed), method = "integrate",
                 cores = cores, limits = c(lower = -5, upper = 5),
                 algoControl = list(reoptimize = TRUE))
confint(fixed, level = 0.95)


# Save ----
saveRDS(list(free_integrate = free_integrate, free_optimize = free_optimize,
             steadyState = steadyState, fixed = fixed),
        "Results/profiles.rds")
