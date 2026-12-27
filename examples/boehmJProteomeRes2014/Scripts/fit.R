# Multistart and the error model by restricted maximum likelihood. Saves Results/fits.rds,
# which profiles.R and plots.R read.

if (!exists("obj")) source("Models/model.R")


# Multistart ----
# Fifty trust-region fits from random starts, sorted by value: the lowest plateau holds the runs
# that reached the best optimum.
set.seed(5555)
fits <- mstrust(obj, pouter, sd = 3, fits = 50, cores = cores, iterlim = 5000) |>
  as.parframe()
plotValues(fits, pseudoLog = TRUE)
best <- as.parvec(fits)


# REML ----
# Maximum likelihood underestimates the standard deviations, because the fitted mean shrinks the
# residuals. reml() counts each data point with one minus the leverage, the stationarity
# condition of the restricted likelihood (Patterson and Thompson 1971), which corrects the
# variances for the degrees of freedom the mean uses.
remlfit <- reml(obj, best)
rbind(ML = best[remlfit$errpars], REML = remlfit$argument[remlfit$errpars])
remlfit$dof     # data points minus the summed leverage, per observable
remlfit$rank    # effective number of mean parameters


# Save ----
dir.create("Results", showWarnings = FALSE)
saveRDS(list(fits = fits, reml = remlfit), "Results/fits.rds")
