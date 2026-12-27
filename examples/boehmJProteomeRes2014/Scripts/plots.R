# Figures of the README from the saved results; writes Plots/.

if (!exists("obj")) source("Models/model.R")
fitted   <- readRDS("Results/fits.rds")
profiles <- readRDS("Results/profiles.rds")
remlfit  <- fitted$reml
dir.create("Plots", showWarnings = FALSE)


# Waterfall ----
# the objective values; the lowest plateau holds the runs that reached the
# best optimum
waterfall <- plotValues(fitted$fits, pseudoLog = TRUE) +
  theme(legend.position = "bottom")
waterfall
ggsave("Plots/waterfall.png", waterfall, width = 7, height = 4.5, dpi = 150, bg = "white")


# Fit with the REML error model ----
# one standard deviation of the REML error model around the prediction
times      <- seq(0, 240, length.out = 200)
prediction <- prd(times, remlfit$argument, deriv = FALSE)
fit <- plot(prediction, data) +
  geom_ribbon(data = as.data.frame(prediction, errfn = e),
              aes(x = time, ymin = value - sigma, ymax = value + sigma),
              linetype = "dashed", alpha = 0.3) +
  theme(legend.position = "none") +
  labs(x = "time [min]", y = "relative signal [%]")
fit
ggsave("Plots/fit.png", fit, width = 9, height = 3.5, dpi = 150, bg = "white")


# Profiles ----
# thresholds of the F distribution, with the effective rank of the REML fit as the number of
# mean parameters
nd <- sum(vapply(data, nrow, 0L))
thresholds <- c("90%" = profileThreshold(0.90, method = "F", n = nd, p = remlfit$rank),
                "95%" = profileThreshold(0.95, method = "F", n = nd, p = remlfit$rank))
profilePlot <- plotProfile(profiles, mode %in% c("data", "prior"), threshold = thresholds)
profilePlot
ggsave("Plots/profiles.png", profilePlot, width = 9, height = 6, dpi = 150, bg = "white")
