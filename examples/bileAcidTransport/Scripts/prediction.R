# Prediction band of the cellular bile acid with closed junctions, from prediction profiles at
# the fit with fixed reflux. Saves Results/prediction.rds, which plots.R reads.

if (!exists("obj")) source("Models/model.R")
bestfit <- readRDS("Results/fits.rds")$fixed


# Prediction profile ----
# The cellular bile acid at time t becomes a parameter v, tied to the model by a data point with
# a small sigma. Along the profile of v the data term is the prediction profile, and the profile
# interval the confidence interval of the prediction.
predictionProfile <- function(t) {
  objv <- normL2(data, g*x*pFixed, times = t, attrName = "data") +
    datapointL2(name = "cellular", time = t, parameter = "v", sigma = 0.1,
                attrName = "validation", condition = "closed")
  pred <- (g*x*pFixed)(t, bestfit, deriv = FALSE)[["closed"]]
  v0   <- unname(pred[pred[, "time"] == t, "cellular"])
  fit  <- trust(objv, c(v = v0, bestfit), rinit = 1)
  profile(objv, fit$argument, "v", method = "integrate",
          stepControl = list(stop = "data"),
          algoControl = list(reoptimize = TRUE))
}

prof20 <- predictionProfile(20)
confint(prof20, val.column = "data")


# Band ----
# the 95% interval at several times
band <- do.call(rbind, lapply(c(0:10, seq(12.5, 50, by = 2.5)), function(t)
  data.frame(time = t, confint(predictionProfile(t), val.column = "data")[c("lower", "upper")])))
band


# Save ----
saveRDS(list(prof20 = prof20, band = band), "Results/prediction.rds")
