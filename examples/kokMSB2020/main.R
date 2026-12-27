# The project from the data to the figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# data, model, objective and published optimum
source("Models/model.R")

# structural identifiability (Python package symident) and the cost of the gradient
source("Scripts/symmetries.R", echo = TRUE)
source("Scripts/gradient.R", echo = TRUE)

# the multistart, an array job on the Helix cluster: step through fit.R, which submits the job and
# collects the fits
if (!file.exists("Results/fits.rds")) stop("Results/fits.rds is missing, see Scripts/fit.R")

# the fits evaluated and continued with the current model
if (!file.exists("Results/check.rds")) source("Scripts/check.R")
if (!file.exists("Results/restart.rds")) source("Scripts/restart.R")

# figures of the README
source("Scripts/plots.R")
