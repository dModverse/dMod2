# Mavoglurant: multistarts of FOCEI and SAEM and the diagnostics of the best FOCEI fit, for the
# model of Models/mavoglurant.R.

source("Models/mavoglurant.R")
source("Scripts/cache.R")
cores <- max(1L, min(20L, parallel::detectCores() - 2L))

## ---- fit
# 100 starts per method by msem(): the initial values and 99 draws around them, N(0, 2) per
# parameter on the log scale, one core per fit. SAEM with up to 2000 averaging iterations: with the
# default 300 the expected Monte Carlo rise of -2 log L stays above `mcTol`.
set.seed(1)
mavoFit <- cachedEm("mavoglurantFOCEI", mavoObj, mavoRandom, mavoInit,
                    method = "focei", fits = 100L, sd = 2, cores = cores, fit = msem)
set.seed(1)
mavoSaem <- cachedEm("mavoglurantSAEM", mavoObj, mavoRandom, mavoInit, control = list(saem = list(nEM = 2000L)),
                     method = "saem", fits = 100L, sd = 2, cores = cores, fit = msem)
mavoFit
mavoSaem
# -2 log L of FOCEI at the best SAEM estimates
em(mavoObj, mavoRandom, mavoSaem$argument, control = list(trustControl = list(iterlim = 0)),
   verbose = FALSE)$value
summary(mavoFit)

## ---- plots
# -2 log L of FOCEI is another approximation than the quadrature that evaluates SAEM: a figure each,
# fits more than `above` over the best on the upper edge
upTo <- function(fit, above)
  ggplot2::scale_y_continuous(limits = c(NA, min(fit$multistart$value) + above), oob = scales::oob_squish_any)
focei <- plotValues(list(FOCEI = mavoFit)) + upTo(mavoFit, 1) +
  ggplot2::labs(title = "Mavoglurant, 100 starts")
ggplot2::ggsave("Plots/mavoglurantWaterfallFOCEI.png", focei, width = 5.5, height = 4.5, dpi = 150, bg = "white")
saem <- plotValues(list(SAEM = mavoSaem)) + upTo(mavoSaem, 5) +
  ggplot2::labs(title = "Mavoglurant, 100 starts")
ggplot2::ggsave("Plots/mavoglurantWaterfallSAEM.png", saem, width = 5.5, height = 4.5, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/mavoglurantFit.png", plot(mavoFit), width = 8, height = 4.5, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/mavoglurantResiduals.png", plotResiduals(mavoFit, nsim = 200, seed = 1),
                width = 10, height = 8, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/mavoglurantCombined.png", plotCombined(mavoFit, conditionsPerPage = 12)[[1]],
                width = 10, height = 7, dpi = 150, bg = "white")
ggplot2::ggsave("Plots/mavoglurantRandomEffects.png", plotRandomEffects(mavoFit), width = 10, height = 8,
                dpi = 150, bg = "white")
ggplot2::ggsave("Plots/mavoglurantVPC.png",
                plotVPC(mavoFit, nsim = 200, bins = 8, pc = TRUE, strata = "dose", seed = 1),
                width = 10, height = 6, dpi = 150, bg = "white")
