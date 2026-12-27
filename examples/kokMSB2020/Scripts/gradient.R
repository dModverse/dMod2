# Cost of the objective at the published optimum, forward against reverse sweep.

if (!exists("obj")) source("Models/model.R")

# The forward sweep integrates the sensitivities of every parameter, on one core or with the
# conditions spread over the cores; the reverse sweep integrates the states forward and the
# adjoint backward, which at 85 parameters is much faster.
system.time(obj(bestfit, deriv = FALSE))
system.time(obj(bestfit))
system.time(obj(bestfit, cores = cores))
system.time(obj(bestfit, sweep = "reverse"))

# At the optimum the gradient is small, so the integration error at the tolerances of the fit
# dominates it. With tighter tolerances, and the reverse sweep checked against them, forward
# and reverse gradient agree. controls() sets them on the objective, which shares them with `x`
# and `prd`, so they are restored afterwards.
options0        <- controls(obj, name = "options")
optionsReverse0 <- controls(obj, name = "optionsReverse")
controls(obj, name = "options") <- modifyList(myOptions, list(atol = 1e-10, rtol = 1e-8))
controls(obj, name = "optionsReverse") <- list(refine = TRUE)
fwd <- obj(bestfit)
rev <- obj(bestfit, sweep = "reverse")
controls(obj, name = "options")        <- options0
controls(obj, name = "optionsReverse") <- optionsReverse0
head(cbind(forward = fwd$gradient, reverse = rev$gradient[names(fwd$gradient)]), 10)
