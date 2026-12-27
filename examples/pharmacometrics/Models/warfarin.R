# Warfarin: 32 subjects, one oral dose; the plasma concentration `cp` and the prothrombin complex
# activity `pca`, whose synthesis the concentration inhibits (a turnover model with maximal
# inhibition 1). Volume, clearance, baseline and turnover rate of the activity vary between
# subjects. Scripts/warfarin.R fits it.

library(dMod2)
dir.create("wd", showWarnings = FALSE)
options(dMod2.outdir = "wd")
# second derivatives forward over reverse for FOCEI, forward over forward for the reported Hessian
dm <- c("forward", "reverse", "forward-forward", "forward-reverse")

data(warfarin)
warfData <- as.datalist(warfarin, splitBy = "condition", keepCovariates = c("dose", "wt", "age", "sex"))
warfNet <- eqnlist() |>
  assignCompartment(Ag = "depot") |>
  assignCompartment(Cc = "central", volume = "V") |>
  assignCompartment(PCA = "effect") |>
  setCompartmentVolume(unit = "1") |>
  addReaction("Ag", "Cc", "Ka * Ag", "absorption") |>
  addReaction("Cc", "", "Cl * Cc", "elimination", rateCompartment = "unit") |>
  addReaction("", "PCA", "kout * pca0 * IC50 / (IC50 + Cc)", "synthesis") |>
  addReaction("PCA", "", "kout * PCA", "degradation")
warfX <- Xs(odemodel(warfNet, modelname = "pm_warf", compile = FALSE, derivMode = dm))
warfG <- Y(c(cp = "Cc", pca = "PCA"), warfX, modelname = "pm_warf_g", compile = FALSE, derivMode = dm)
# the error of cp combined from an absolute and a relative part, positive also where the solver
# leaves cp at or below 0
warfE <- Y(c(cp = "sqrt(sigma_cp_abs^2 + (sigma_cp_rel * cp)^2)", pca = "sigma_pca"), warfG,
           attachInput = FALSE, modelname = "pm_warf_e", compile = FALSE, derivMode = dm)
warfTable <- attr(warfData, "condition.grid")
warfTable$ID <- rownames(warfTable)
warfTrafo <- branch(define(NULL, "x <- x", x = c("Ka", "V", "Cl", "IC50", "kout", "pca0", "Ag", "Cc", "PCA",
                                                  "sigma_cp_abs", "sigma_cp_rel", "sigma_pca")),
                    table = warfTable) |>
  insert("Ag <- d", d = dose) |>
  insert("Cc <- 0") |>
  insert("PCA <- pca0") |>
  insert("x <- exp(x)", x = c("Ka", "V", "Cl", "IC50", "kout", "pca0", "sigma_cp_abs", "sigma_cp_rel",
                               "sigma_pca")) |>
  insert(V + Cl + pca0 + kout ~ 1 + (1 | ID))
warfP <- P(warfTrafo, method = "explicit", modelname = "pm_warf_p", compile = FALSE, derivMode = dm)
compile(warfX, warfG, warfE, warfP, output = "pm_warf_all")
warfObj <- normL2(warfData, warfG * warfX * warfP, errmodel = warfE)
warfRandom <- randomEffects(warfP)
warfInit <- c(Ka = 0, V = 2, Cl = -2, IC50 = 0, kout = -3, pca0 = 4.6, sigma_cp_abs = log(0.1),
              sigma_cp_rel = log(0.1), sigma_pca = log(5), omega_V_V = log(0.3), omega_Cl_Cl = log(0.3),
              omega_pca0_pca0 = log(0.3), omega_kout_kout = log(0.3))
