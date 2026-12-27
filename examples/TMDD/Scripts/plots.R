#
# The figures of the README, from the fits in Results/, written to Plots/.

if (!exists("obj")) source("Models/model.R")
source("Scripts/cache.R")
library(ggplot2)

savePng <- function(name, plot, width = 8, height = 5)
  ggsave(file.path("Plots", paste0(name, ".png")), plot, width = width, height = height, dpi = 150, bg = "white")

# Data ----
sim$censored <- sim$value <= log(lloq)
P <- ggplot(sim, aes(time, value, group = ID, color = factor(dose))) +
  geom_hline(yintercept = log(lloq), linetype = "dashed", color = "gray50") +
  geom_line(alpha = 0.5) +
  geom_point(aes(shape = censored), size = 1.6) +
  scale_shape_manual(values = c(`FALSE` = 19, `TRUE` = 4), labels = c("measured", "below LLOQ")) +
  scale_color_dMod2() +
  labs(x = "time [days]", y = "ln free drug [nmol/L]", color = "dose [nmol]", shape = NULL) +
  theme_dMod2() +
  theme(legend.position = "bottom")
savePng("data", P)

# Multistarts ----
fit <- restoreEm("Results/focei.rds", obj, random, ctrl)
quad <- readRDS("Results/quadrature.rds")
# -2 log L of FOCEI is another approximation than the quadrature: a figure each; fits
# more than 10 above the best lie on the upper edge
upTo <- function(fit, above)
  scale_y_continuous(limits = c(NA, min(fit$multistart$value) + above), oob = scales::oob_squish_any)
savePng("waterfallFOCEI", plotValues(list(FOCEI = fit)) + upTo(fit, 10), width = 5.5, height = 4.5)
savePng("waterfallQuadrature", plotValues(list(quadrature = quad)) + upTo(quad, 10),
        width = 5.5, height = 4.5)

# Best fits ----

# estimates with 95% Wald intervals of the FOCEI fit against the truth, on the log scale, and the
# first local optimum several FOCEI fits share, more than 2 above the best value
se <- sqrt(pmax(diag(vcov(fit)), 0))[names(init)]
starts <- fit$multistart
other <- which(starts$value > min(starts$value, na.rm = TRUE) + 2)
branch <- unlist(starts[other[which.min(starts$value[other])], names(init)])
est <- data.frame(parameter = factor(names(init), rev(names(init))), truth = init, focei = fit$argument[names(init)],
                  quadrature = quad$argument[names(init)], branch = branch[names(init)], se = se)
P <- ggplot(est, aes(y = parameter)) +
  geom_errorbar(aes(xmin = focei - 1.96 * se, xmax = focei + 1.96 * se), width = 0.3, orientation = "y",
                color = dMod2_colors[[1]]) +
  geom_point(aes(x = focei, color = "FOCEI"), size = 2) +
  geom_point(aes(x = quadrature, color = "quadrature"), shape = 1, size = 3) +
  geom_point(aes(x = branch, color = "FOCEI, local optimum"), shape = 2, size = 2.5) +
  geom_point(aes(x = truth, color = "truth"), shape = 4, size = 3, stroke = 1.2) +
  scale_color_manual(values = c(FOCEI = dMod2_colors[[1]], quadrature = dMod2_colors[[3]],
                                `FOCEI, local optimum` = dMod2_colors[[5]], truth = dMod2_colors[[2]]),
                     breaks = c("FOCEI", "quadrature", "FOCEI, local optimum", "truth"),
                     guide = guide_legend(override.aes = list(shape = c(19, 1, 2, 4)))) +
  labs(x = "log value, FOCEI with 95% Wald interval", y = NULL, color = NULL) +
  theme_dMod2() +
  theme(legend.position = "bottom")
savePng("estimates", P, width = 8, height = 5.5)

# Diagnostics ----
#
# The first 15 subjects, doses 10 and 30, where the censored readings begin after a few days.
# CWRES linearize around the modes and leave out the censored readings; NPDE come from
# simulations of the fitted model and take the censored readings by their simulated fraction.
savePng("predictions", plotCombined(fit, ncol = 5, conditionsPerPage = 15)[[1]] +
          labs(x = "time [days]", y = "ln free drug [nmol/L]"), width = 10, height = 7)
savePng("residuals", plotResiduals(fit, type = c("CWRES", "NPDE"), nsim = 500, seed = 1), width = 9, height = 6)
attr(residuals(fit, type = "NPDE", nsim = 500, seed = 1), "tests")
savePng("randomEffects", plotRandomEffects(fit), width = 9, height = 6)
savePng("vpc", plotVPC(fit, nsim = 500, bins = c(0, (head(times, -1) + tail(times, -1)) / 2, 60), pc = TRUE,
                    logScale = TRUE, strata = "dose", seed = 1), width = 10, height = 7)
