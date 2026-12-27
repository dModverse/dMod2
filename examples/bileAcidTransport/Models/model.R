# Bile acid transport in hepatocytes: uptake from the buffer, sinusoidal and canalicular export,
# and reflux from the canaliculi, with tight junctions closed and opened. Data, model, the three
# parametrizations of the analysis and their objectives; the other scripts of this project start
# with source("Models/model.R").

library(dMod2)
library(ggplot2)

# generated sources and shared objects in wd/, reused when nothing changed
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
cores <- detectFreeCores()


# Data ----
# Bile acid amounts in the buffer and in the cells, closed and open junctions.
data(badata)
data <- as.datalist(badata)
plot(data) + labs(color = "junctions")


# Model ----
reactions <- eqnlist() |>
  addReaction("TCA_buffer", "TCA_cell", "k_import*TCA_buffer", "uptake") |>
  addReaction("TCA_cell", "TCA_buffer", "k_export_sinus*TCA_cell", "sinusoidal export") |>
  addReaction("TCA_cell", "TCA_cana", "k_export_cana*TCA_cell", "canalicular export") |>
  addReaction("TCA_cana", "TCA_buffer", "k_reflux*TCA_cana", "reflux into the buffer")
reactions

model <- odemodel(reactions, modelname = "ba_ode", compile = FALSE)
x <- Xs(model)

# the cells hold the canaliculi, both seen through one scale
observables <- eqnvec(buffer = "s*TCA_buffer", cellular = "s*(TCA_cana + TCA_cell)")
g <- Y(observables, x, modelname = "ba_obs", compile = FALSE)
innerpars <- getParameters(x, g)


# Parametrizations ----
# Free start: the buffer starts empty, every other parameter is estimated on log10, and open
# junctions get a reflux rate of their own.
trafo <- eqnvec() |>
  define("x <- x", x = innerpars) |>
  define("TCA_buffer <- 0") |>
  insert("x <- 10^y", x = .currentSymbols, y = toupper(.currentSymbols)) |>
  branch(conditions = c("closed", "open")) |>
  insert("K_REFLUX <- K_REFLUX_OPEN", conditionMatch = "open")
p <- P(trafo, modelname = "ba_trafo", compile = FALSE)

# Steady-state start: the canaliculi start in balance with the cells at the reflux of closed
# junctions, since the junctions open at time 0, and the scale is fixed to 1.
trafoSS <- eqnvec() |>
  define("x <- x", x = innerpars) |>
  define("TCA_buffer <- 0") |>
  define("TCA_cana <- TCA_cell*k_export_cana/k_reflux") |>
  insert("x <- 10^y", x = .currentSymbols, y = toupper(.currentSymbols)) |>
  branch(conditions = c("closed", "open")) |>
  define("k_reflux <- 10^K_REFLUX_OPEN", conditionMatch = "open") |>
  insert("S <- 0")
pSS <- P(trafoSS, modelname = "ba_trafo_ss", compile = FALSE)

# Fixed reflux: as the steady-state start, with the reflux of open junctions fixed to a fast rate
trafoFixed <- trafoSS |>
  define("k_reflux <- 10^6", conditionMatch = "open")
pFixed <- P(trafoFixed, modelname = "ba_trafo_fixed", compile = FALSE)

compile(g, x, p, pSS, pFixed, output = "bamodel", cores = cores)


# Objectives ----
# A weak prior keeps the non-identifiable directions of the free start finite; the fixed reflux
# needs none.
pouter <- structure(rep(-1, length(getParameters(p))), names = getParameters(p))
obj    <- normL2(data, g*x*p, attrName = "data") +
  constraintL2(pouter, sigma = 4, attrName = "prior")

pouterSS <- structure(rep(-1, length(getParameters(pSS))), names = getParameters(pSS))
objSS    <- normL2(data, g*x*pSS, attrName = "data") +
  constraintL2(pouterSS, sigma = 20, attrName = "prior")

objFixed <- normL2(data, g*x*pFixed, attrName = "data")

times <- seq(0, 50, length.out = 300)
