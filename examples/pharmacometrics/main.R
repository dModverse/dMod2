# The three mixed-effects models, each with fits and figures, run from the project root.
#
# Results/ holds the saved results of the expensive steps; a missing file is computed. To compute a
# step again, delete the file and those computed from it.

# theophylline: multistarts of FOCEI, quadrature and SAEM, 5 min on 20 cores
if (!file.exists("Results/multistart.rds")) source("Scripts/theophyllineMultistart.R")
source("Scripts/theophylline.R", echo = TRUE)

# warfarin, 55 min
source("Scripts/warfarin.R", echo = TRUE)

# mavoglurant, 4.8 h
source("Scripts/mavoglurant.R", echo = TRUE)
