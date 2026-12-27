# Theophylline: twelve subjects, one oral dose each, a one-compartment model with first-order
# absorption; absorption rate, volume and clearance vary between subjects. The multistarts of
# FOCEI, quadrature and SAEM come from theophyllineMultistart.R; here their summary and the
# diagnostics of the FOCEI fit on the upper plateau.

## ---- model
source("Models/theophylline.R")
source("Scripts/cache.R")

## ---- multistart
saved <- readRDS("Results/multistart.rds")
# per method -2 log L of the flip-flop optimum and of the upper plateau, which the fit from `init`
# (start 1) reaches, and the starts within 1 of each
plateaus <- t(vapply(saved$multistart, function(r) {
  low <- min(r$value, na.rm = TRUE)
  up <- r$value[r$start == 1]
  c(flipflop = low, flipflopHits = sum(r$value - low < 1, na.rm = TRUE), upper = up,
    upperHits = sum(abs(r$value - up) < 1, na.rm = TRUE))
}, numeric(4)))
round(plateaus, 2)
# wall-clock seconds of the 200 fits per method on `saved$cores` cores
saved$seconds
saved$cross

## ---- fit
# The lower optimum is the flip-flop solution: absorption slower than elimination and a volume
# far below body water. The FOCEI fit from `init`, physiological values, stays on the upper plateau.
theoFit <- cachedEm("theophyllineFOCEIupper", obj, random, init, verbose = FALSE)
summary(theoFit)
signif(rbind(upper = exp(theoFit$argument[c("Ka", "V", "Cl")]),
             flipflop = exp(saved$best$FOCEI[c("Ka", "V", "Cl")])), 3)
c(upper = theoFit$value, flipflop = min(saved$multistart$FOCEI$value, na.rm = TRUE))

## ---- plots
# -2 log L of FOCEI is another approximation than the quadrature that also evaluates SAEM: a figure of its own
focei <- plotValues(saved$multistart["FOCEI"], pseudoLog = TRUE) + ggplot2::labs(title = "Theophylline, 200 starts")
ggplot2::ggsave("Plots/theophyllineWaterfallFOCEI.png", focei, width = 5.5, height = 4.5, dpi = 150, bg = "white")
marginal <- plotValues(saved$multistart[c("quadrature", "SAEM")], pseudoLog = TRUE) +
  ggplot2::labs(title = "Theophylline, 200 starts")
ggplot2::ggsave("Plots/theophyllineWaterfallQuadratureSAEM.png", marginal, width = 9, height = 4.5, dpi = 150,
                bg = "white")
ggplot2::ggsave("Plots/theophyllineFit.png", plot(theoFit), width = 8, height = 4.5, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/theophyllineResiduals.png", plotResiduals(theoFit, nsim = 500, seed = 1),
                width = 10, height = 8, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/theophyllineCombined.png", plotCombined(theoFit), width = 10, height = 7, dpi = 150,
                bg = "white")
ggplot2::ggsave("Plots/theophyllineRandomEffects.png", plotRandomEffects(theoFit), width = 10, height = 6,
                dpi = 150, bg = "white")
ggplot2::ggsave("Plots/theophyllineVPC.png", plotVPC(theoFit, nsim = 500, bins = 8, seed = 1),
                width = 8, height = 5, dpi = 150, bg = "white")
