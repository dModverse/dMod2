# Remove Detected Symmetries by Reparameterization

Computes a parameter transformation that removes the non-identifiable
directions of a
[`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md)
result. For a scaling, one coordinate is fixed to 1. A general direction
is replaced by the invariants of that direction, represented by new
parameters `q_<k>` and determined up to the degree bounds `dPoly`,
`dDarboux` and `dExp`. The computation is performed by the Python
package `symident`.

## Usage

``` r
symmetryReduction(
  object,
  fixed = NULL,
  positive = NULL,
  dPoly = 3L,
  dDarboux = 2L,
  dExp = 2L,
  separable = TRUE,
  reportZeroCompatibility = FALSE,
  alternatives = FALSE,
  allowOpen = TRUE,
  allowChecked = TRUE,
  check = TRUE,
  workCap = 4000L,
  branch = NULL,
  ...
)
```

## Arguments

- object:

  A `symmetrydetection` result from
  [`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md).

- fixed:

  Coordinates with known values; scalings removed by them are dropped.
  `NULL` (default) uses the gauge of `object`.

- positive:

  Coordinates known to be positive: `TRUE` (all), `FALSE` (none) or a
  character vector. `NULL` (default) uses the declaration of the
  detection in `object`.

- dPoly:

  Degree bound of polynomial and rational invariants. Defaults to 3.

- dDarboux:

  Degree bound of the Darboux polynomials. Defaults to 2.

- dExp:

  Numerator degree bound of exponential factors; `0` skips them.
  Defaults to 2.

- separable:

  Logical. Solve separable blocks by quadratures. Defaults to `TRUE`.

- reportZeroCompatibility:

  Logical. Report which coordinates each block can drive to 0. Defaults
  to `FALSE`.

- alternatives:

  Logical. Also return the reparametrizations of the other valid pins in
  `$alternatives`. Defaults to `FALSE`.

- allowOpen:

  Logical. Reduce the directions with a closed form and retain those of
  level `"open"` with a warning; with `FALSE` such a direction is an
  error. A direction of level `"verified"` and an unproven section claim
  cause a warning. Defaults to `TRUE`.

- allowChecked:

  Logical. Reduce also on a direction of level `"checked"`, which is
  confirmed at random points but not proven, and on a result whose
  saturation check failed, with a warning; with `FALSE` either is an
  error. Defaults to `TRUE`.

- check:

  Logical. Repeat the detection on the model with the trafo applied and
  record in `checks$loop` whether exactly the remaining directions are
  detected. Defaults to `TRUE`; `FALSE` reduces the computation time for
  large models.

- workCap:

  Maximum number of candidate sections in the search of one block;
  reaching it is recorded in `limits`. Defaults to 4000.

- branch:

  With a discrete symmetry of `symmetryDetection(mode = "global")`: the
  side of the fixed set of the symmetry as an inequality, e.g.
  `"k01 > k12"`, whose reparametrization becomes the trafo: free values
  in the positive orthant map one to one onto that side, chained with
  the section. Without it every branch is in `$alternatives`;
  `$discrete$branches` lists them with `injective`, `reach`, `unproven`
  and the `boundary`. Defaults to `NULL`.

- ...:

  Not used.

## Value

An object of class `symmetryreduction`:

- `blocks`:

  one entry per set of coupled directions, with `kind` (that of the
  directions, `"curved"` where they differ), `choices` (the sets of
  coordinates that can be pinned in a scaling block), `invariants`,
  `section`, `newParameters` (the invariant represented by each
  `q_<k>`), `solvedDomain`, `coverage` and `status` (`"fixed"`,
  `"reduced"`, `"invariant_only"` or `"unresolved"`), `level`,
  `generatorLevel` (the lowest level of the directions in the block),
  `unproven` (the claims of the section that are not proven) and, for a
  curved block, `count` (`"exact"` or `"upper bound"`), `injective` and
  `reach`. A section on a face (`face`) contains `faceWhy`, the reason
  why continuity of the model up to the face is not established (`NULL`
  if it is), and `faceLevel`, `"checked"` when the resting state under
  `equilibrate` is checked at random points only.

- `level`:

  the degree of certainty of the reduction, the lowest over the reduced
  blocks: `"exact"`, `"verified"` or `"checked"` (a direction rests on a
  closed form verified with an error bound, or checked without one, or a
  face on a checked resting state) or `"open"` (a claim of a section is
  not proven, listed under `unproven`).

- `assumptions`:

  the assumptions of the reduction: `domain` (the declared positive
  coordinates) and `starts` (the sides of switches declared at the
  start), with `errorBound`, the probability that a verified closed form
  is wrong.

- `limits`:

  the work caps that terminated a section or invariant search.

- `checks`:

  `pins` and `invariants`, whether every pin is satisfied under the
  trafo and every invariant of a block maps to the matching new
  parameter over Q, `failed`, and with `check = TRUE` `loop`: the
  `directions` the reduced model has, the number `expected`, `rank`,
  `dim` and `rankStatus`, and `ok`.

- `zeroCompatibility`:

  with `reportZeroCompatibility = TRUE`, the sets of coordinates that
  can vanish together and the `condition` for it.

- `trafo`:

  an [eqnvec](https://dmodverse.github.io/dMod2/reference/eqnvec.md)
  over all coordinates for
  [`P()`](https://dmodverse.github.io/dMod2/reference/P.md) or
  `symmetryDetection(trafo = )`; `NULL` if nothing was reduced.

- `removed`, `remaining`:

  labels of the directions.

- `dependent`:

  labels of directions that depend on the others and require no
  reduction.

- `partial`:

  labels of removed directions whose reparametrization covers only part
  of the positive orthant.

- `alternatives`:

  the other reparametrizations, each with `trafo`, `removed`,
  `remaining`, `rational` and `pins`.

- `discrete`:

  with discrete symmetries in `object` (see
  [`discreteSymmetries()`](https://dmodverse.github.io/dMod2/reference/discreteSymmetries.md)):
  the `symmetries` that can map a point of the domain into it, the
  `fundamentalDomain`, inequalities that select one point of each of
  their orbits, and the `coordinates` of these inequalities, those of
  the reduced model for a model with directions.

- `coordinates`, `fixed`, `settings`, `call`:

  provenance.

[`print()`](https://rdrr.io/r/base/print.html) displays the result, the
trafo, the new parameters and the sections,
[`summary()`](https://rdrr.io/r/base/summary.html) also one line per
block. Both accept `width`,
[`summary()`](https://rdrr.io/r/base/summary.html) also `verbose` and
`detailed`, which adds an explanation of each section.

## Details

A reparametrization is returned only if it is valid on the domain
declared by `positive`. A `q_<k>` that takes both signs is marked
`[real-valued]` and is estimated on a linear scale; a reparametrization
valid only for positive values of the `q_<k>` has
`coverage = "partial"`. [`print()`](https://rdrr.io/r/base/print.html)
lists the invariant represented by each `q_<k>`.

## See also

[`symmetryDetection()`](https://dmodverse.github.io/dMod2/reference/symmetryDetection.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md)

## Examples

``` r
f <- eqnvec(m = "ktx - dm*m", p = "ktl*m - dp*p")
g <- eqnvec(y = "p")
res <- symmetryDetection(f, g, reconstruct = TRUE, verbose = FALSE)
red <- symmetryReduction(res)
red
#> Reduced 1 of 1 direction.
#> 
#> Trafo (non-identity entries)
#>   ktl = 1
#> 
#> Sections:
#>   {X₁}  ktl = 1
#>   summary(x, detailed = TRUE) explains each section.
red$trafo
#> Idx Inner <- Outer
#>   1    dm <- dm
#>   2    dp <- dp
#>   3   ktl <- 1
#>   4   ktx <- ktx
#>   5     m <- m
#>   6     p <- p
symmetryDetection(f, g, trafo = red$trafo, verbose = FALSE)$identifiable
#> [1] TRUE
```
