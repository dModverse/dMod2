# 10. PEtab import and export

PEtab is the exchange format for ODE parameter estimation problems. A
PEtab problem consists of an SBML model and tables of measurements,
observables, conditions and parameters, which are linked by a YAML file.
The script `petab.R` exports the guide model at the best fit as a PEtab
problem and imports it again, in the same way as problems of the [PEtab
benchmark
collection](https://github.com/Benchmarking-Initiative/Benchmark-Models-PEtab).

## PEtab export

[`exportPEtab()`](https://dmodverse.github.io/dMod2/reference/exportPEtab.md)
writes the reactions as SBML, the observables, errors and data, and the
[parameter
transformation](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#def-parameter-transformation)
`p` with fixed values and values per condition. PEtab 2, the default,
does not support parameter scales: values of parameters that enter as
[`exp()`](https://rdrr.io/r/base/Log.html) are written on linear scale,
with a warning. The
[gauge](https://dmodverse.github.io/dMod2/articles/methods-symmetries.html#def-gauge)
of
[Symmetries](https://dmodverse.github.io/dMod2/articles/guide-symmetries.md)
is exported as fixed values.

- **State at rest.** `steadyState = pSS` defines a pre-equilibration, a
  [steady
  state](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#def-steady-state)
  before time 0, shared by both conditions. One species per [conserved
  total](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#conserved-quantities)
  is initialized at the total (`NfkIkb`, `Ikk`), all others at 0.
- **Event.** `events = events` writes the
  [event](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-event)
  at time 0 as the `TNF` value of the condition.
- **Errors.** Imaging readouts are assigned the [error
  model](https://dmodverse.github.io/dMod2/articles/methods-objective.html#def-error-model);
  for blots, the standard deviations of the data are written as noise
  parameters per measurement.

``` r

# the estimated parameters at the best fit, the gauge as fixed values on the linear scale of the
# model
best <- as.parvec(readRDS("Results/fits.rds"))
yaml <- exportPEtab(data, reactions, observables = g, p = p, pouter = best, errors = e,
                    fixed = exp(gauge), steadyState = pSS, events = events,
                    modelID = "oppelt", dir = "Results/petab", overwrite = TRUE)
list.files("Results/petab")
#> [1] "conditions_oppelt.tsv"   "experiments_oppelt.tsv" 
#> [3] "measurements_oppelt.tsv" "observables_oppelt.tsv" 
#> [5] "oppelt.xml"              "oppelt.yaml"            
#> [7] "parameters_oppelt.tsv"
```

The export uses the best fit of `fit.R`, loaded from `Results/fits.rds`.
Each experiment starts with the pre-equilibration at \\t = -\infty\\,
followed by the experiment condition at 0:

``` r

read.delim("Results/petab/experiments_oppelt.tsv")
#>                experimentId time conditionId
#> 1     preequilibration__TNF -Inf            
#> 2     preequilibration__TNF    0         TNF
#> 3 preequilibration__control -Inf            
#> 4 preequilibration__control    0     control
read.delim("Results/petab/conditions_oppelt.tsv")
#>   conditionId targetId targetValue
#> 1         TNF      TNF           1
#> 2     control      TNF           0
```

## PEtab import

[`importPEtab()`](https://dmodverse.github.io/dMod2/reference/importPEtab.md)
constructs the `prdfn`, the
[`obsfn`s](https://dmodverse.github.io/dMod2/articles/methods-objective.html#def-obsfn)
of observables and errors, the `parfn`, the data and the `objfn`; a
pre-equilibration is represented by a
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md). With
`compile = FALSE`, the sources are compiled separately by
[`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md).

``` r

petab <- importPEtab(yaml, backend = "cppDE", options = list(atol = 1e-10, rtol = 1e-8),
                     modelname = "oppelt_petab", compile = FALSE)
```

``` r

compile(petab$prd, petab$e, output = "oppelt_petab", cores = 6)
```

``` r

# the data term of model.R and the objective of the problem read back
c(model.R = attr(obj(c(best, gauge), deriv = FALSE), "data"),
  PEtab   = petab$obj(petab$bestfit, deriv = FALSE)$value)
#>   model.R     PEtab 
#> -511.1689 -511.1690
```

The imported problem reproduces the [data
term](https://dmodverse.github.io/dMod2/articles/methods-objective.html#data-term)
of `model.R` at the best fit. `petab$bestfit` contains the nominal
values on the problem scales, `petab$parlower` and `petab$parupper`
contain the bounds.

## SBML models

[`exportSbml()`](https://dmodverse.github.io/dMod2/reference/exportSbml.md)
writes species with compartments, reactions, parameters and initial
assignments; concentration rates are multiplied by the [compartment
volume](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#def-compartment-volume),
and
[`importSbml()`](https://dmodverse.github.io/dMod2/reference/importSbml.md)
reverts this by division.
[`importSbml()`](https://dmodverse.github.io/dMod2/reference/importSbml.md)
returns the equation list in `reactions`, parameter and initial values,
observables, assignment rules and events:

``` r

sbml <- importSbml("Results/petab/oppelt.xml")
names(sbml)
#> [1] "reactions"        "pars"             "inits"            "observables"     
#> [5] "assignmentRules"  "events"           "eventsSource"     "compartmentInits"
#> [9] "renamed"
c(states = length(sbml$reactions$states), reactions = length(sbml$reactions$rates))
#>    states reactions 
#>        23        38
identical(sort(sbml$reactions$states), sort(reactions$states))
#> [1] TRUE
```

`exportSbml(reactions, parameters, inits, filepath)` writes an equation
list without PEtab tables.

## Formats and limits

- SBML and PEtab run through reticulate with `python-libsbml`;
  `DMOD_LIBSBML_PYTHON` selects the interpreter.
- The import supports PEtab 1 and 2. `exportPEtab(formatVersion = "1")`
  preserves scales but writes condition expressions that only dMod2 can
  read.
- [`exportPEtab()`](https://dmodverse.github.io/dMod2/reference/exportPEtab.md)
  supports events at time 0 that replace a state and rejects all others.

Reference:
[`exportPEtab()`](https://dmodverse.github.io/dMod2/reference/exportPEtab.md),
[`importPEtab()`](https://dmodverse.github.io/dMod2/reference/importPEtab.md),
[`exportSbml()`](https://dmodverse.github.io/dMod2/reference/exportSbml.md),
[`importSbml()`](https://dmodverse.github.io/dMod2/reference/importSbml.md)

[← 9. Alignment of relative data
measurements](https://dmodverse.github.io/dMod2/articles/guide-alignment.md)
\| [11. Remote computing
→](https://dmodverse.github.io/dMod2/articles/guide-remote-computing.md)
