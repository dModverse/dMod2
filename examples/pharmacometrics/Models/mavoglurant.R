# Mavoglurant: 120 subjects, an infusion of 10 min (20 min in one occasion) as a time switch, 78
# subjects on two occasions. Two compartments; clearances scale with weight to the power 0.75,
# volumes with weight. Clearance, the central and peripheral volume and the intercompartmental
# clearance vary between subjects, the clearance also between the occasions of a subject,
# `(1 | ID:OCC)`. Scripts/mavoglurant.R fits it.

library(dMod2)
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
dm <- c("forward", "reverse", "forward-forward", "forward-reverse")

data(mavoglurant)
mavoData <- as.datalist(mavoglurant, splitBy = "condition",
                        keepCovariates = c("ID", "OCC", "dose", "duration", "AGE", "SEX", "WT", "HT"))
mavoNet <- eqnlist() |>
  assignCompartment(C1 = "central", volume = "V1") |>
  assignCompartment(C2 = "peripheral", volume = "V2") |>
  setCompartmentVolume(unit = "1") |>
  addReaction("", "C1", "piecewise(dose / duration, time < duration, 0)", "infusion", rateCompartment = "unit") |>
  addReaction("C1", "", "CL * C1", "elimination", rateCompartment = "unit") |>
  addReaction("C1", "C2", "Q * C1", "distribution", rateCompartment = "unit") |>
  addReaction("C2", "C1", "Q * C2", "redistribution", rateCompartment = "unit")
# solver tolerances 1e-10: at the defaults the solver error, absolute in mg/L, moves -2 log L by
# about 1e-3, more than the fit resolves
mavoX <- Xs(odemodel(mavoNet, modelname = "pm_mavo", compile = FALSE, derivMode = dm),
            options = list(atol = 1e-10, rtol = 1e-10))
# the dose in mg, the concentration in ng/mL
mavoG <- Y(c(cp = "1000 * C1"), mavoX, modelname = "pm_mavo_g", compile = FALSE, derivMode = dm)
mavoE <- Y(c(cp = "sqrt(sigma_abs^2 + (sigma_rel * cp)^2)"), mavoG, attachInput = FALSE, modelname = "pm_mavo_e",
           compile = FALSE, derivMode = dm)
mavoTable <- attr(mavoData, "condition.grid")
mavoTable$ID <- as.character(mavoTable$ID)
mavoTrafo <- branch(define(NULL, "x <- x", x = c("CL", "V1", "Q", "V2", "C1", "C2", "dose", "duration", "sigma_abs",
                                                 "sigma_rel")),
                    table = mavoTable) |>
  insert("dose <- d", d = dose) |>
  insert("duration <- u", u = duration) |>
  insert("x <- 0", x = c("C1", "C2")) |>
  insert("x <- x * (w / 70)^0.75", x = c("CL", "Q"), w = WT) |>
  insert("x <- x * w / 70", x = c("V1", "V2"), w = WT) |>
  insert("x <- exp(x)", x = c("CL", "V1", "Q", "V2", "sigma_abs", "sigma_rel")) |>
  insert(CL ~ 1 + (1 | ID) + (1 | ID:OCC)) |>
  insert(V1 + Q + V2 ~ 1 + (1 | ID))
mavoP <- P(mavoTrafo, method = "explicit", modelname = "pm_mavo_p", compile = FALSE, derivMode = dm)
compile(mavoX, mavoG, mavoE, mavoP, output = "pm_mavo_all")
mavoObj <- normL2(mavoData, mavoG * mavoX * mavoP, errmodel = mavoE)
mavoRandom <- randomEffects(mavoP)
mavoInit <- c(CL = log(30), V1 = log(40), Q = log(30), V2 = log(150), sigma_abs = log(1), sigma_rel = log(0.2),
              omega_CL_CL = log(0.3), omega_V1_V1 = log(0.3), omega_Q_Q = log(0.3), omega_V2_V2 = log(0.3),
              omega_CL_ID_OCC_CL_ID_OCC = log(0.15))
