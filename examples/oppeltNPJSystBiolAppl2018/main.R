# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# the multistarts and profiles take many core hours; Scripts/helix.R runs them on the Helix cluster

# full model: data, objective, Lie symmetries (Python package symident), multistart, profiles
source("Models/model.R")
if (!file.exists("Results/symmetries.rds")) source("Scripts/symmetries.R")
if (!file.exists("Results/fits.rds")) source("Scripts/fit.R")
if (!file.exists("Results/profiles.rds")) source("Scripts/profiles.R")

# one fit, derivatives and the Hessian sources of trust(), for the guide
if (!file.exists("Results/onefit.rds")) source("Scripts/onefit.R")
if (!file.exists("Results/sensitivities.rds")) source("Scripts/sensitivities.R")
if (!file.exists("Results/optimizers.rds")) source("Scripts/optimizers.R")

# reduced model: fit and profiles, variants, discrete symmetry, prediction band
source("Models/reduced.R")
if (!file.exists("Results/reduced.rds")) source("Scripts/refit.R")
if (!file.exists("Results/variants.rds")) source("Scripts/variants.R")
if (!file.exists("Results/discrete.rds")) source("Scripts/discrete.R")
if (!file.exists("Results/fundamental.rds")) source("Scripts/fundamental.R")
if (!file.exists("Results/prediction.rds")) source("Scripts/prediction.R")

# the changes by DCF
if (!file.exists("Results/dcfL1.rds")) source("Scripts/dcf.R")

# the model as a PEtab problem
source("Scripts/petab.R", echo = TRUE)

# figures of the README
source("Scripts/plots.R")
