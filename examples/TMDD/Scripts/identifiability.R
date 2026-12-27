#
# Structural identifiability from the free drug alone. With the dose known and the target at the
# steady state, R(0) = R0 and ksyn = kdeg R0; total target is not measured.

if (!exists("obj")) source("Models/model.R")

start <- eqnvec(C = "dose / V", Cp = "0", R = "R0", RC = "0", ksyn = "kdeg * R0")
identifiability <- symmetryDetection(as.eqnvec(net), eqnvec(lcp = "log(C)"), fixed = "dose",
                                     trafo = c(start, eqnvec(setNames(parameters, parameters)), eqnvec(dose = "dose")))
identifiability
