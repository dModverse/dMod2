#
# FOCEI and quadrature, each as a multistart of 100 fits by msem() on one core per fit. The starts:
# the reference `init` and 99 draws around it, N(0, 2) per parameter on the log scale, the same
# for both methods. The best fit of each is saved with the multistart table, without the model parts.

if (!exists("obj")) source("Models/model.R")
source("Scripts/cache.R")

cores <- max(1L, min(20L, parallel::detectCores() - 2L))

# Multistarts ----
#
# Every quadrature fit checks the nodes at the estimate by importance sampling, 256 points per
# group.
set.seed(1)
fit <- cachedEm("Results/focei.rds", obj, random, init, control = ctrl, method = "focei", fits = 100L,
                sd = 2, cores = cores, fit = msem)
set.seed(1)
quad <- cachedEm("Results/quadrature.rds", obj, random, init, control = ctrl, method = "quadrature",
                 fits = 100L, sd = 2, cores = cores, fit = msem)
fit
quad
table(focei = fit$multistart$stop)
table(quadrature = quad$multistart$stop)

# Best fits ----
summary(fit)
# -2 log L of FOCEI at the quadrature estimates
em(obj, random, quad$argument, control = modifyList(ctrl, list(trustControl = list(iterlim = 0))),
   verbose = FALSE)$value
round(cbind(truth = init, focei = fit$argument[names(init)], quadrature = quad$argument[names(init)],
            se = sqrt(pmax(diag(vcov(fit)), 0))[names(init)]), 3)
