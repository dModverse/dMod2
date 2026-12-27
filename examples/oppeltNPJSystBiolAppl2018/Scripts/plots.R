# Figures from the saved results: the multistart, the parameters of the best fits, the best fit
# against the data, the prediction band and the L1 paths of DCF. Writes the PNGs of README.md to
# Plots/.

# model.R, unless it ran in this session
if (!exists("obj")) source("Models/model.R")

## ---- load
library(ggplot2)
fits <- readRDS("Results/fits.rds")
best <- as.parvec(fits)

## ---- waterfall
# every fit on a pseudo-log scale; each plateau is a local optimum
waterfall <- plotValues(fits, pseudoLog = TRUE) +
  theme(legend.position = "bottom", legend.key.width = unit(3, "lines"))
waterfall

## ---- parameters
# the parameters of the fits on the best plateaus, one color per plateau
parameters <- plotPars(fits, value < min(value) + 5) +
  coord_flip() +
  scale_x_discrete(limits = rev) +
  labs(x = NULL, y = "log value", color = "plateau")
parameters

## ---- prediction
# the best fit with one standard deviation of the error model as a band, each observable up to
# the last time point of the data of the observable, at least 30 minutes
times <- seq(0, 360, length.out = 361)
last <- pmax(with(lbind(data), tapply(time, name, max)), 30)
prediction <- plotCombined(prd(times, c(best, gauge), deriv = FALSE), data,
                           time <= last[as.character(name)], errfn = e) +
  facet_wrap(~name, scales = "free", ncol = 4) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "time [min]", y = "log signal [a.u.]", color = "Treatment", fill = "Treatment")
prediction

## ---- band
# the prediction band of nuclear IκBα in the stimulated cells, from prediction.R
if (!exists("prdReduced")) source("Models/reduced.R")
controls(gReduced, name = "attachInput") <- TRUE
bandData <- readRDS("Results/prediction.rds")$band
bestReduced <- as.parvec(readRDS("Results/reduced.rds")$fits)
# the course from the first time of the band on, where the log scale is finite
course <- data.frame(time = times,
                     value = prdReduced(times, c(bestReduced, gaugeReduced), deriv = FALSE)$TNF[, "nIkb"])
course <- course[course$time >= min(bandData$time), ]
band <- ggplot(course, aes(time, value)) +
  geom_ribbon(data = bandData, aes(x = time, ymin = lower, ymax = upper), inherit.aes = FALSE, alpha = 0.3) +
  geom_line() +
  scale_x_continuous(breaks = seq(0, 360, 60)) +
  scale_y_log10() +
  labs(x = "time [min]", y = "nuclear IκBα [total NFκB]") +
  theme_dMod2()
band

## ---- dcfpaths
# the differences by DCF over the strength of the L1 penalty, from dcf.R, in color those kept at
# the selected strength
dcfL1 <- readRDS("Results/dcfL1.rds")
paths <- data.frame(lambda = rep(as.numeric(rownames(dcfL1$path)), ncol(dcfL1$path)),
                    difference = rep(sub("^eta_(.*)_DCF$", "\\1", colnames(dcfL1$path)),
                                     each = nrow(dcfL1$path)),
                    value = as.vector(dcfL1$path))
paths <- paths[paths$lambda > 0, ]
kept <- sub("^eta_(.*)_DCF$", "\\1", dcfL1$selected)
dcfpaths <- ggplot(paths, aes(lambda, value, group = difference)) +
  geom_vline(xintercept = dcfL1$lambda, linetype = 2, color = "gray50") +
  geom_line(data = paths[!paths$difference %in% kept, ], color = "gray75") +
  geom_line(data = paths[paths$difference %in% kept, ], aes(color = difference)) +
  scale_x_log10(breaks = 10^(-2:4), labels = trimws(format(10^(-2:4), scientific = FALSE, drop0trailing = TRUE))) +
  labs(x = expression(lambda), y = expression(Delta ~ "[log]"), color = NULL) +
  theme_dMod2()
dcfpaths

## ---- figures
# the figures of README.md
dir.create("Plots", showWarnings = FALSE)
figure <- function(plot, name, height) ggsave(file.path("Plots", paste0(name, ".png")), plot,
                                              width = 9, height = height, dpi = 150, bg = "white")
figure(waterfall, "waterfall", 4.5)
figure(parameters, "parameters", 9)
figure(prediction, "prediction", 9)
figure(band, "band", 3.5)
figure(dcfpaths, "dcfpaths", 4)
