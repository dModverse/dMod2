# Multistarts of the theophylline model of guide chapter 7 by FOCEI, quadrature and SAEM, and
# the two optima they reach, each evaluated by every method. Saves Results/multistart.rds, which
# the guide reads.

source("Models/theophylline.R")
cores <- max(1L, min(20L, parallel::detectCores() - 2L))

## ---- multistart
# 200 starts per method, from the same draws, each run to the end; SAEM with up to 500 burn-in and
# 1000 averaging iterations
methods <- c(FOCEI = "focei", quadrature = "quadrature", SAEM = "saem")
controls <- list(FOCEI = list(), quadrature = list(), SAEM = list(saem = list(nBurnin = 500, nEM = 1000)))
ms <- lapply(names(methods), function(m) {
  set.seed(1)
  seconds <- system.time(fit <- msem(obj, random, init, method = methods[[m]], fits = 200, sd = 1,
                                     control = controls[[m]], cores = cores))[["elapsed"]]
  fit$seconds <- seconds
  fit
})
names(ms) <- names(methods)

## ---- crosscheck
# the best fit of every method refitted by every other method from the estimates of that fit, so that the
# values of the optima compare on the scale of each method
best <- lapply(ms, function(f) f$argument)
cross <- do.call(rbind, lapply(names(best), function(from) do.call(rbind, lapply(names(methods), function(by) {
  fit <- tryCatch(em(obj, random, best[[from]], method = methods[[by]], control = controls[[by]],
                     verbose = FALSE),
                  error = function(err) NULL)
  data.frame(from = from, by = by, value = if (is.null(fit)) NA else fit$value,
             converged = !is.null(fit) && isTRUE(fit$converged),
             Ka = if (is.null(fit)) NA else exp(fit$argument[["Ka"]]),
             V = if (is.null(fit)) NA else exp(fit$argument[["V"]]))
}))))

## ---- save
saved <- list(multistart = lapply(ms, `[[`, "multistart"), best = best, cross = cross,
              seconds = vapply(ms, `[[`, 0, "seconds"), cores = cores)
# the md5 of the script, which the guide checks on reading
attr(saved, "stamp") <- list(md5 = tools::md5sum("Scripts/theophyllineMultistart.R"),
                             dMod2 = packageVersion("dMod2"))
saveRDS(saved, "Results/multistart.rds")
