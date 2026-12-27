# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# data, model and objective
source("Models/model.R")

# multistart with REML and profiles, about two minutes on four cores
if (!file.exists("Results/fits.rds")) source("Scripts/fit.R")
if (!file.exists("Results/profiles.rds")) source("Scripts/profiles.R")

# the PEtab import against the hand-built model
source("Scripts/petab.R", echo = TRUE)

# figures of the README
source("Scripts/plots.R")
