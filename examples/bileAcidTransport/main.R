# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# data, model and the objectives of the three parametrizations
source("Models/model.R")

# multistarts, profiles and prediction band, about three minutes on four cores
if (!file.exists("Results/fits.rds")) source("Scripts/fit.R")
if (!file.exists("Results/profiles.rds")) source("Scripts/profiles.R")
if (!file.exists("Results/prediction.rds")) source("Scripts/prediction.R")

# figures of the README
source("Scripts/plots.R")
