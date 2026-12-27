# Structural identifiability of the model before the gauge of model.R.

if (!exists("obj")) source("Models/model.R")

# A symmetry is a direction in parameter space along which the observables do not change. Over
# all 25 conditions the model has four, all scaling symmetries. symident takes the switches from
# the environment variables `SYMIDENT_<NAME>`: `Sys.setenv(SYMIDENT_MSOLVE = "/opt/msolve/bin/msolve")`
# uses an msolve installed elsewhere, `SYMIDENT_CACHE` moves the cache it installs msolve into.
structural <- symmetryDetection(reactions, observables, trafo = trafo, events = doses,
                                cores = cores)
summary(structural)

# Each generator has components +theta_i or -theta_i: with a factor lambda > 0, the parameters
# marked + are multiplied by lambda and those marked - divided by it, and the observables stay
# the same. The data fix only the products and ratios this rescaling leaves alone; the gauge in
# model.R holds one parameter of each generator fixed.
