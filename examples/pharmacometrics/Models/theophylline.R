# Theophylline: twelve subjects, one oral dose each, a one-compartment model with first-order
# absorption; absorption rate, volume and clearance vary between subjects. The model of guide
# chapter 7, which Scripts/theophyllineMultistart.R and Scripts/theophylline.R load.

library(dMod2)
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
reactions <- eqnlist() |>
  assignCompartment(Ag = "depot") |>
  assignCompartment(Cc = "central", volume = "V") |>
  setCompartmentVolume(unit = "1") |>
  addReaction("Ag", "Cc", "Ka * Ag", "absorption") |>
  addReaction("Cc", "", "Cl * Cc", "elimination", rateCompartment = "unit")
dm <- c("forward", "reverse", "forward-forward", "forward-reverse")
x <- Xs(odemodel(reactions, modelname = "theo", compile = FALSE, derivMode = dm))
g <- Y(c(cp = "Cc"), x, modelname = "theo_g", compile = FALSE, derivMode = dm)
e <- Y(c(cp = "sigma"), g, attachInput = FALSE, modelname = "theo_e", compile = FALSE,
       derivMode = dm)
data(Theoph, package = "datasets")
Theoph$Subject <- as.character(Theoph$Subject)
data <- as.datalist(data.frame(name = "cp", time = Theoph$Time, value = Theoph$conc, sigma = NA_real_,
                               condition = Theoph$Subject))
subjects <- sort(unique(Theoph$Subject))
table <- data.frame(ID = subjects, dose = tapply(Theoph$Dose * Theoph$Wt, Theoph$Subject, `[`, 1)[subjects],
                    weight = tapply(Theoph$Wt, Theoph$Subject, `[`, 1)[subjects], row.names = subjects)
trafo <- branch(define(NULL, "x <- x", x = c("Ka", "V", "Cl", "Ag", "Cc", "sigma")), table = table) |>
  insert("Ag <- dose", dose = dose) |>
  insert("Cc <- 0") |>
  insert("x <- exp(x)", x = c("Ka", "V", "Cl", "sigma")) |>
  insert(Ka + V + Cl ~ 1 + (1 | ID))
p <- P(trafo, method = "explicit", modelname = "theo_p", compile = FALSE, derivMode = dm)
compile(x, g, e, p, output = "theo")
random <- randomEffects(p)
obj <- normL2(data, g * x * p, errmodel = e)
init <- c(Ka = 0, V = 3, Cl = 0.7, sigma = log(0.5))
