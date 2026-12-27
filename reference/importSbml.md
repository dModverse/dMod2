# Import an SBML Model

Reads an SBML Level 3 file. Requires rjson and reticulate, which
provides a Python with `python-libsbml`; the environment variable
`DMOD_LIBSBML_PYTHON` specifies the path of an alternative Python
interpreter. Kinetic laws are divided by the volume of their
compartment.

## Usage

``` r
importSbml(modelpath, keep = NULL)
```

## Arguments

- modelpath:

  Path to the SBML file.

- keep:

  Parameter ids that are retained as symbols although the SBML defines
  them by an `<initialAssignment>`; a constant assignment becomes the
  default value. Any other initial assignment is substituted into the
  rates, initial values and observables. For a compartment named in
  `keep` the id is retained as volume symbol, also at size 1. Default
  `NULL`.

## Value

A list with components

- `reactions`:

  The model as an
  [eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md).

- `pars`:

  Named numeric, the parameter values.

- `inits`:

  Named character, the initial value of each state.

- `observables`:

  Named list of observable formulas, possibly empty.

- `assignmentRules`:

  Named list of the formulas of the assignment rules and of the
  parameter initial assignments not named in `keep`, already substituted
  into rates, initial values and observables.

- `events`:

  An
  [eventlist](https://dmodverse.github.io/dMod2/reference/eventlist.md)
  or `NULL`, including the rescaling of states when an event changes a
  compartment volume.

- `eventsSource`:

  An
  [eventlist](https://dmodverse.github.io/dMod2/reference/eventlist.md)
  or `NULL`, the event assignments of the SBML file only.

- `compartmentInits`:

  Named character, the initial size of each compartment modified by an
  event; the volume of such a compartment is represented by the id.

- `renamed`:

  Named character, the new ids of SBML ids that are not valid R or C++
  names, named by the old ids.

## See also

[`exportSbml()`](https://dmodverse.github.io/dMod2/reference/exportSbml.md),
[`importPEtab()`](https://dmodverse.github.io/dMod2/reference/importPEtab.md)

## Examples

``` r
f <- addReaction(eqnlist(), from = "A", to = "B", rate = "k1*A")
f <- addReaction(f, from = "B", to = "", rate = "k2*B")
file <- file.path(tempdir(), "model.xml")
exportSbml(f, parameters = c(k1 = 0.5, k2 = 0.1), inits = c(A = 1, B = 0),
           filepath = file)
model <- importSbml(file)
model$reactions
#> 
#>   Check Educt -> Product       Rate Description
#> 1           A ->       B 1 * k1 * A           1
#> 2           B ->         1 * k2 * B           2
model$pars
#>          k1          k2 defaultComp 
#>         0.5         0.1         1.0 
```
