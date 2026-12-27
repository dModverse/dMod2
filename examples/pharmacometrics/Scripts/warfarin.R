# Warfarin: multistarts of FOCEI and SAEM and the diagnostics of the best FOCEI fit, for the
# model of Models/warfarin.R.

source("Models/warfarin.R")
source("Scripts/cache.R")
cores <- max(1L, min(20L, parallel::detectCores() - 2L))

## ---- fit
# 100 starts per method by msem(): the initial values and 99 draws around them, N(0, 2) per
# parameter on the log scale, one core per fit; the same seed gives both methods the same starts.
# SAEM with up to 5000 averaging iterations: with the default 300 the expected Monte Carlo rise of
# -2 log L stays above `mcTol`.
set.seed(1)
warfFit <- cachedEm("warfarinFOCEI", warfObj, warfRandom, warfInit, method = "focei", fits = 100L, sd = 2,
                    cores = cores, fit = msem)
set.seed(1)
warfSaem <- cachedEm("warfarinSAEM", warfObj, warfRandom, warfInit, control = list(saem = list(nEM = 5000L)),
                     method = "saem", fits = 100L, sd = 2, cores = cores, fit = msem)
warfFit
warfSaem
# -2 log L of FOCEI at the best SAEM estimates
em(warfObj, warfRandom, warfSaem$argument, control = list(trustControl = list(iterlim = 0)),
   verbose = FALSE)$value
summary(warfFit)

## ---- plots
# -2 log L of FOCEI is another approximation than the quadrature that evaluates SAEM: a figure each,
# fits more than 130 above the best on the upper edge
upTo <- function(fit, above)
  ggplot2::scale_y_continuous(limits = c(NA, min(fit$multistart$value) + above), oob = scales::oob_squish_any)
focei <- plotValues(list(FOCEI = warfFit)) + upTo(warfFit, 130) +
  ggplot2::labs(title = "Warfarin, 100 starts")
ggplot2::ggsave("Plots/warfarinWaterfallFOCEI.png", focei, width = 5.5, height = 4.5, dpi = 150, bg = "white")
saem <- plotValues(list(SAEM = warfSaem)) + upTo(warfSaem, 130) +
  ggplot2::labs(title = "Warfarin, 100 starts")
ggplot2::ggsave("Plots/warfarinWaterfallSAEM.png", saem, width = 5.5, height = 4.5, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/warfarinFit.png", plot(warfFit), width = 8, height = 7, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/warfarinResiduals.png", plotResiduals(warfFit, nsim = 500, seed = 1),
                width = 10, height = 8, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/warfarinCombined.png", plotCombined(warfFit, conditionsPerPage = 8)[[1]],
                width = 13, height = 7, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/warfarinRandomEffects.png", plotRandomEffects(warfFit), width = 10, height = 7,
                dpi = 150, bg = "white")
ggplot2::ggsave("Plots/warfarinVPC.png", plotVPC(warfFit, nsim = 500, bins = 8, seed = 1),
                width = 9, height = 6, dpi = 150, bg = "white")
