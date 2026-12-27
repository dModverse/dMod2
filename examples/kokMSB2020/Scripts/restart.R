# Four stored fits from different heights of the waterfall, continued with trust() of the current
# dMod2 and the default tolerances. Saves Results/restart.rds.

if (!exists("obj")) source("Models/model.R")
fits <- readRDS("Results/fits.rds")

ranks   <- c(1, 10, 30, 60)
ordered <- order(fits$value)
restart <- do.call(rbind, parallel::mclapply(ranks, function(k) {
  i  <- ordered[k]
  t0 <- Sys.time()
  fit <- trust(obj, as.parvec(fits, i), rinit = 1, iterlim = 500)
  data.frame(rank = k, start = fits$value[i], value = fit$value, converged = fit$converged,
             stopReason = fit$stopReason, iterations = fit$iterations,
             minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}, mc.cores = cores))
restart

saveRDS(restart, "Results/restart.rds")
