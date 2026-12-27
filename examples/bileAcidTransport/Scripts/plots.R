# Figures of the README from the saved results; writes Plots/.

if (!exists("obj")) source("Models/model.R")
fitted     <- readRDS("Results/fits.rds")
profiles   <- readRDS("Results/profiles.rds")
prediction <- readRDS("Results/prediction.rds")
dir.create("Plots", showWarnings = FALSE)


# Waterfalls ----
# the objective values of each multistart
waterfall <- plotValues(list(`free start` = fitted$free, `steady-state start` = fitted$steadyState),
                        pseudoLog = TRUE) +
  theme(legend.position = "bottom")
waterfall
ggsave("Plots/waterfall.png", waterfall, width = 8, height = 4.5, dpi = 150, bg = "white")


# Local optima of the free start ----
# one prediction per plateau of the waterfall
optima <- predict(g*x*p, times = times, pars = unique(subset(fitted$free, converged)), data = data)
localOptima <- ggplot(optima, aes(time, value, color = factor(round(.value, 1)),
                                  group = interaction(condition, .value))) +
  geom_line() +
  geom_errorbar(data = attr(optima, "data"),
                aes(x = time, ymin = value - sigma, ymax = value + sigma),
                inherit.aes = FALSE, width = 0) +
  geom_point(data = attr(optima, "data"), color = "black") +
  facet_grid(name ~ condition, scales = "free_y") +
  theme_dMod2() +
  scale_color_dMod2() +
  labs(color = "objective value")
localOptima
ggsave("Plots/localOptima.png", localOptima, width = 8, height = 5, dpi = 150, bg = "white")


# Profiles of the free start ----
profilesFree <- plotProfile(list(integrate = profiles$free_integrate,
                                 optimize = profiles$free_optimize),
                            mode %in% c("data", "prior")) +
  labs(color = "method")
profilesFree
ggsave("Plots/profilesFree.png", profilesFree, width = 9, height = 5.5, dpi = 150, bg = "white")

# S, TCA_CELL and TCA_CANA compensate each other along the profile of S
pathsS <- plotPaths(profiles$free_integrate, whichPar = "S") + theme(legend.position = "none")
pathsS
ggsave("Plots/pathsS.png", pathsS, width = 8, height = 5, dpi = 150, bg = "white")


# Profiles of the steady-state start and with fixed reflux ----
profilesSS <- plotProfile(list(`steady-state start` = profiles$steadyState,
                               `fixed reflux` = profiles$fixed),
                          mode %in% c("data", "prior")) +
  labs(color = NULL)
profilesSS
ggsave("Plots/profilesSteadyState.png", profilesSS, width = 9, height = 4.5, dpi = 150,
       bg = "white")


# Fit with fixed reflux ----
fit <- plot((g*x*pFixed)(times, fitted$fixed, deriv = FALSE), data) +
  labs(color = "junctions")
fit
ggsave("Plots/fit.png", fit, width = 8, height = 3.5, dpi = 150, bg = "white")


# Prediction band ----
pred <- subset(as.data.frame((g*x*pFixed)(times, fitted$fixed, deriv = FALSE)),
               condition == "closed" & name == "cellular")
band <- ggplot(pred, aes(time, value)) +
  geom_ribbon(data = prediction$band, aes(x = time, ymin = lower, ymax = upper),
              inherit.aes = FALSE, alpha = 0.3) +
  geom_line() +
  geom_point(data = prediction$band, aes(y = lower), shape = 4) +
  geom_point(data = prediction$band, aes(y = upper), shape = 4) +
  theme_dMod2() +
  labs(x = "time", y = "cellular bile acid", title = "closed junctions: 95% prediction band")
band
ggsave("Plots/band.png", band, width = 7, height = 4, dpi = 150, bg = "white")
