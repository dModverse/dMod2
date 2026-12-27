# The PEtab form of the problem, shipped with dMod2: the import rebuilds the model from SBML and
# the tables. At the published optimum both forms give the same sum of squares.

if (!exists("obj")) source("Models/model.R")

# the explicit modelname keeps the files of the import apart from the hand-built ones
petab <- importPEtab(system.file("extdata", "petab_boehm", "Boehm.yaml", package = "dMod2"),
                     backend = "cppDE", cores = cores, modelname = "boehm_petab",
                     options = myOptions)
published <- petab$bestfit[outerpars]
c(hand  = attr(obj(published, deriv = FALSE), "chi2"),
  PEtab = attr(petab$obj(published, deriv = FALSE), "chi2"))
