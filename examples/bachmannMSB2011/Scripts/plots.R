# Figures from the saved fits: the multistart, the parameters of the best fits and the best fit
# against the data. Writes the PNGs of README.md to Plots/.

# model.R, unless it ran in this session
if (!exists("obj")) source("Models/model.R")

## ---- load
library(ggplot2)
fits <- readRDS("Results/fits.rds")
best <- as.parvec(fits)
# the best fit evaluated by the current model, equal to the saved value
c(saved = min(fits$value), now = obj(best, deriv = FALSE)$value)

## ---- waterfall
waterfall <- plotValues(fits) + theme(legend.position = "bottom", legend.key.width = unit(3, "lines"))
waterfall

## ---- parameters
# the dynamic parameters of the plateaus within 4 of the best value, one color per plateau
dynamic <- grep("^(scale|offset|sd)[0-9]*_", names(best), invert = TRUE, value = TRUE)
keep <- c(setdiff(names(fits), attr(fits, "parameters")), dynamic)
parameters <- plotPars(fits[, keep], value < min(value) + 4) +
  coord_flip() +
  scale_x_discrete(limits = rev) +
  scale_y_continuous(breaks = seq(-4, 12, 2)) +
  guides(x = guide_axis()) +
  labs(x = NULL, y = "log10 value", color = "plateau")
parameters

## ---- helpers
# what each condition recorded; the error model `e` draws one standard deviation as a band
recorded <- unique(paste(bachmann$condition, bachmann$name))
times <- seq(0, 240, length.out = 500)
minutes <- scale_x_continuous(breaks = seq(0, 240, 60))
# panel titles without the unit, which the axis names
observable <- as_labeller(function(name) sub("_au", "", name))

## ---- reference
long <- prd(times, best, conditions = "long", deriv = FALSE)
reference <- plotCombined(long, data["long"], paste(condition, name) %in% recorded, errfn = e) +
  facet_wrap(~name, scales = "free", labeller = observable) +
  minutes +
  labs(x = "time [min]", y = "log10 signal [a.u.]") +
  theme(legend.position = "none")
reference

## ---- perturbations
perturbed <- rownames(grid)[grid$experiment %in% c("actd", "cisoe", "socs3oe", "shp1oe")]
shown <- c("pJAK2_au", "pEpoR_au", "pSTAT5_au", "CIS_au")
pred <- prd(times, best, conditions = perturbed, deriv = FALSE)
perturbations <- c(actd = "actinomycin D", cisoe = "CIS overexpressed",
                   socs3oe = "SOCS3 overexpressed", shp1oe = "SHP1 overexpressed")
perturbation <- plotCombined(pred, data[perturbed], paste(condition, name) %in% recorded, name %in% shown,
             aesthetics = list(color = "perturbation", group = "condition"), errfn = e) +
  facet_grid(rows = vars(name), cols = vars(factor(experiment, names(perturbations), perturbations)),
             scales = "free_y", labeller = labeller(name = observable)) +
  scale_color_dMod2(limits = c("control", unname(perturbations))) +
  scale_fill_dMod2(limits = c("control", unname(perturbations))) +
  scale_x_continuous(breaks = c(0, 120, 240)) +
  labs(x = "time [min]", y = "log10 signal [a.u.]", color = NULL) +
  theme(legend.position = "bottom", panel.spacing.x = unit(1, "lines"))
perturbation

## ---- dose
# the dose swept through one condition per experiment, with the scales and measurement time of the experiment
doseData <- subset(bachmann, grepl("^dr", experiment))
doses <- 10^seq(log10(min(doseData$epo_level)), log10(max(doseData$epo_level)), length.out = 300)
inner <- p(best, deriv = FALSE)
sweep <- function(ex) {
  cn   <- rownames(grid)[grid$experiment == ex][1]
  tt   <- unique(doseData$time[doseData$experiment == ex])
  seen <- unique(doseData$name[doseData$experiment == ex])
  pin  <- setNames(as.numeric(inner[[cn]]), names(inner[[cn]]))
  do.call(rbind, lapply(doses, function(d) {
    pin["epo_level"] <- d
    out <- as.data.frame((g * x)(sort(unique(c(0, tt))), pin, deriv = FALSE), errfn = e)
    cbind(out[out$time == tt & out$name %in% seen, c("name", "value", "sigma")], epo_level = d, experiment = ex)
  }))
}
dosePred <- do.call(rbind, lapply(unique(doseData$experiment), sweep))
# each dose response is measured at one time
at <- tapply(doseData$time, doseData$experiment, `[`, 1)
measuredAt <- function(ex) factor(paste(at[ex], "min"), paste(sort(at), "min"))
dosePred$measured <- measuredAt(dosePred$experiment)
doseData$measured <- measuredAt(doseData$experiment)
dose <- ggplot(dosePred, aes(epo_level, value, color = measured, fill = measured)) +
  geom_ribbon(aes(ymin = value - sigma, ymax = value + sigma), alpha = 0.25, linetype = 0,
              show.legend = FALSE) +
  geom_line() +
  geom_point(data = doseData) +
  facet_wrap(~name, scales = "free_y", labeller = observable) +
  scale_x_log10(breaks = 10^(-9:-5), labels = scales::label_log()) +
  scale_color_dMod2() +
  scale_fill_dMod2() +
  theme_dMod2() +
  labs(x = "Epo [units/cell]", y = "log10 signal [a.u.]", color = "measured at", fill = "measured at")
dose

## ---- figures
# the figures of README.md
dir.create("Plots", showWarnings = FALSE)
figure <- function(plot, name, width, height) ggsave(file.path("Plots", paste0(name, ".png")), plot,
                                                     width = width, height = height, dpi = 150, bg = "white")
figure(waterfall, "waterfall", 9, 4.5)
figure(parameters, "parameters", 10, 9)
figure(reference, "reference", 10, 6)
figure(perturbation, "perturbations", 10, 8)
figure(dose, "dose", 10, 5.5)
