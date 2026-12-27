# Figures of the README from the saved fits and the published optimum; writes Plots/.

if (!exists("obj")) source("Models/model.R")
fits  <- readRDS("Results/fits.rds")
check <- readRDS("Results/check.rds")
dir.create("Plots", showWarnings = FALSE)


# Waterfall ----
# the objective values; fits on the same plateau ended in the same optimum
waterfall <- plotValues(fits, pseudoLog = TRUE) +
  theme(legend.position = "bottom")
waterfall
ggsave("Plots/waterfall.png", waterfall, width = 8, height = 4.5, dpi = 150, bg = "white")

# convergence test of trust() with the current model: the decrease the full Gauss-Newton step
# predicts, against the distance to the best value; the best fit is drawn at 10^-3, the dashed
# line is mtol of the fits
check$delta <- check$value - min(check$value)
convergence <- ggplot(check, aes(pmax(delta, 1e-3), newtonDecrease)) +
  geom_point() +
  geom_hline(yintercept = 1e-5, linetype = "dashed") +
  scale_x_log10(labels = scales::label_log()) +
  scale_y_log10(labels = scales::label_log()) +
  theme_dMod2() +
  labs(x = "objective value above the best", y = "decrease predicted by the Newton step")
convergence
ggsave("Plots/convergence.png", convergence, width = 6, height = 4, dpi = 150, bg = "white")


# Published optimum ----
# Lines are the model, points the data with one standard deviation. The plots
# follow Figures 3, 5 and 7 of the publication.
times      <- sort(unique(c(seq(0, 32, by = 0.1), 24 + seq(0, 1, by = 0.02))))
prediction <- prd(times, bestfit, deriv = FALSE)
fit        <- as.data.frame(prediction, data = mydataL)

.blots <- c(paste0(c("pSTAT1", "pSTAT2", "IRF9", "tSTAT1", "tSTAT2"), "_",
                   rep(c("Cyt", "Nuc"), each = 5)), "USP18_Cyt")
.mRNAs <- grep("_mRNA$", unique(kok$name), value = TRUE)

# plotCombined() draws model and data of the conditions the filters select,
# colored by a covariate of the data
.doses <- function(...)
  scale_color_viridis_c(transform = "log10", end = 0.9, breaks = 10^(-1:4), ...,
                         labels = function(d) format(d, scientific = FALSE,
                                                     drop0trailing = TRUE))

# Single dose ----
singleBlots <- plotCombined(prediction, mydataL, experiment == "WT", ifn2 == 0, ifn1 > 0,
             name %in% .blots, aesthetics = list(color = "ifn1"), scales = "free_y") +
  .doses() +
  coord_cartesian(xlim = c(0, 24)) +
  scale_x_continuous(breaks = seq(0, 24, 8)) +
  labs(x = "time [h]", y = "log signal [a.u.]", color = "IFN [U/ml]")
singleBlots
ggsave("Plots/singleDoseBlots.png", singleBlots, width = 10, height = 7, dpi = 150, bg = "white")

singleMRNA <- plotCombined(prediction, mydataL, experiment == "WT", ifn2 == 0, ifn1 > 0,
             name %in% .mRNAs, aesthetics = list(color = "ifn1"), scales = "free_y") +
  .doses() +
  coord_cartesian(xlim = c(0, 24)) +
  scale_x_continuous(breaks = seq(0, 24, 8)) +
  labs(x = "time [h]", y = "log fold change", color = "IFN [U/ml]")
singleMRNA
ggsave("Plots/singleDoseMRNA.png", singleMRNA, width = 10, height = 6, dpi = 150, bg = "white")

# Second dose ----
# Without prestimulation the response to 5000 U/ml is that of `WT_5000_0`,
# shifted to 24 h, since every condition starts at the same steady state.
.naive <- function(df) {
  df <- df[df$condition == "WT_5000_0" & df$time <= 8, ]
  transform(df, time = time + 24, condition = "naive", ifn1 = NA)
}
.second <- function(df) df$experiment == "WT" & df$ifn2 == 5000
.late   <- c("pSTAT1_Nuc", "pSTAT2_Nuc", "pSTAT1_Cyt", "pSTAT2_Cyt", "USP18_Cyt")
.model  <- rbind(subset(fit, .second(fit) & name %in% .late),
                 subset(.naive(fit), name %in% .late))
.data   <- rbind(subset(kok, .second(kok) & name %in% .late),
                 subset(.naive(kok), name %in% .late))
secondDose <- ggplot(.model, aes(time, value, color = ifn1, group = condition)) +
  geom_line() +
  geom_errorbar(data = .data, aes(ymin = value - sigma, ymax = value + sigma),
                width = 0, alpha = 0.6) +
  geom_point(data = .data, size = 1) +
  facet_wrap(~name, scales = "free_y") +
  coord_cartesian(xlim = c(24, 30)) +
  .doses(na.value = "black") +
  theme_dMod2() +
  labs(x = "time [h]", y = "log signal [a.u.]", color = "prestimulation\n[U/ml]",
       title = "5000 U/ml at 24 h, black without prestimulation")
secondDose
ggsave("Plots/secondDose.png", secondDose, width = 9, height = 5.5, dpi = 150, bg = "white")

# USP18 knock-down and overexpression ----
usp18 <- plotCombined(prediction, mydataL,
             condition %in% c("WT_5000_0", "WT_5000_5000", "USP18kd_5000_0",
                              "USP18kd_5000_5000", "USP18oe_0_5000"),
             name %in% c("USP18_Cyt", "tSTAT1_Cyt", "pSTAT1_Cyt", "pSTAT2_Cyt"),
             aesthetics = list(color = "experiment", linetype = "ifn2 > 0"), scales = "free_y") +
  geom_vline(xintercept = 24, linetype = "dotted") +
  scale_color_dMod2(limits = c("WT", "USP18kd", "USP18oe")) +
  scale_linetype_manual(values = c(`FALSE` = "solid", `TRUE` = "dashed"), labels = c("no", "yes")) +
  labs(x = "time [h]", y = "log signal [a.u.]", color = "cell line", linetype = "dose at 24 h")
usp18
ggsave("Plots/usp18.png", usp18, width = 9, height = 5.5, dpi = 150, bg = "white")

# Sensitization ----
# The response is the area under the occupied ISRE sites in the 4 h after a dose.
# The ratio is the response after a prestimulation over that without; above 1 the
# prestimulation sensitizes the cell, below 1 it desensitizes it.
.auc <- function(pars, from) {
  tt  <- seq(from, from + 4, by = 0.02)
  occ <- x(sort(unique(c(0, tt))), pars, deriv = FALSE)[[1]]
  occ <- occ[occ[, "time"] >= from, "OccISREbs"]
  sum(diff(tt) * (head(occ, -1) + tail(occ, -1)) / 2)
}
.pin  <- p(bestfit, deriv = FALSE, conditions = "WT_10_5000")[[1]]
.ref  <- .auc(replace(.pin, c("first", "second"), c(10*5000, 0)), 0)
.dose <- 10^seq(-1, 4, length.out = 60)
sensitization <- data.frame(
  dose  = .dose,
  ratio = sapply(.dose, function(d) .auc(replace(.pin, "first", 10*d), 24)) / .ref)

sensitizationPlot <- ggplot(sensitization, aes(dose, ratio)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line() +
  # the prestimulation doses measured
  geom_rug(data = data.frame(dose = unique(kok$ifn1[.second(kok)])),
           aes(x = dose), inherit.aes = FALSE, sides = "b", color = "gray50") +
  scale_x_log10(breaks = 10^(-1:4), labels = scales::label_log()) +
  theme_dMod2() +
  labs(x = "prestimulation at 0 h [U/ml]",
       y = "ISRE response to 5000 U/ml at 24 h,\nrelative to no prestimulation")
sensitizationPlot
ggsave("Plots/sensitization.png", sensitizationPlot, width = 7, height = 4.5, dpi = 150,
       bg = "white")
