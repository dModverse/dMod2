# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# data, model and objective
source("Models/model.R")

# multistart, about 100 core hours
if (!file.exists("Results/fits.rds")) source("Scripts/fit.R")

# comparison with the PEtab problem of the benchmark collection, and export
source("Scripts/petab.R", echo = TRUE)

# figures of the README
source("Scripts/plots.R")
