# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# model, simulated data and objective
source("Models/model.R")

# Lie symmetries (Python package symident)
source("Scripts/identifiability.R", echo = TRUE)

# FOCEI and quadrature from 100 starts each
source("Scripts/fit.R", echo = TRUE)

# figures of the README
source("Scripts/plots.R")
