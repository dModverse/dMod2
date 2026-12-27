# 4. Optimization

dMod2 [\[1\]](#ref-kaschek2019dmod) minimizes \\-2 \log L\\ (with a
[prior](https://dmodverse.github.io/dMod2/articles/methods-objective.html#prior),
\\-2 \log\\ of the posterior) by the [trust-region
method](https://dmodverse.github.io/dMod2/articles/methods-trust.html#trust-region-method)
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md).
Multistart optimization is performed by
[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md).
This chapter applies both to the model of [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.md) with
the
[gauge](https://dmodverse.github.io/dMod2/articles/methods-symmetries.html#def-gauge)
of
[Symmetries](https://dmodverse.github.io/dMod2/articles/guide-symmetries.md).
The derivations are given in [Methods \> Trust-region
optimization](https://dmodverse.github.io/dMod2/articles/methods-trust.md).

## Trust-region method

Each iteration minimizes a [quadratic
model](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-quadratic-model)
inside a ball of
[radius](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-radius)
\\r\\ with initial value `rinit`. The [ratio of actual to predicted
decrease](https://dmodverse.github.io/dMod2/articles/methods-trust.html#radius-update)
determines the acceptance of the step and the update of the radius. A
trial point at which the evaluation of the objective fails is rejected.
With `stepControl$nonmonotone` in \\(0, 1)\\, steps that increase the
objective can also be accepted ([nonmonotone
acceptance](https://dmodverse.github.io/dMod2/articles/methods-trust.html#nonmonotone-acceptance)),
and the best iterate is returned.

`parlower` and `parupper` set
[bounds](https://dmodverse.github.io/dMod2/articles/methods-trust.html#bound-constraints).
`boundary = "reflective"` (default) restricts the iterates to the
interior and lists parameters at a bound in `atBound`;
`boundary = "clip"` removes these parameters from the
[subproblem](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-subproblem)
and uses
[Gauss-Newton](https://dmodverse.github.io/dMod2/articles/methods-trust.html#gauss-newton-approximation)
only.

### Termination criteria

`stopReason` reports the criterion that terminated the optimization:

| `stopReason` | test | `converged` |
|----|----|----|
| `"gradient"` | largest gradient entry, scaled by the distance to a bound, at most `gtol` | `TRUE` |
| `"fvalue"` | an accepted step changed the value by less than `ftol` | `TRUE` |
| `"preddiff"` | predicted decrease below `mtol` | `TRUE` |
| `"step"` | step norm below `xtol` (default 0, off) | `TRUE` |
| `"stagnation"` | five rejected steps in a row, value flat within `ftol` | `TRUE` where the full Newton step, negative curvature included, predicts at most `mtol` |
| `"radius"` | radius below `rmin`, or a step that no longer changes the parameters | `FALSE` |
| `"objfun"` | three failed evaluations in a row | `FALSE` |
| `"iterlim"` | `iterlim` iterations | `FALSE` |

The criteria `"gradient"`, `"fvalue"` and `"preddiff"` additionally
require that the predicted decrease of the full Newton step is at most
`mtol` ([Methods \> Termination
criteria](https://dmodverse.github.io/dMod2/articles/methods-trust.html#termination-criteria)).
`ftol` and `gtol` should not be set below the numerical error; `model.R`
defines them as `tolerances`, which is passed as `tolControl`.

## Model Hessian

| `hessianMethod` | model Hessian | the objective returns |
|----|----|----|
| `"gn"` | Gauss-Newton | value, gradient, Gauss-Newton Hessian |
| `"exact"` | exact ([Newton](https://dmodverse.github.io/dMod2/articles/methods-trust.html#exact-hessian)) | value, gradient, exact Hessian |
| `"bfgs"` | damped [BFGS update](https://dmodverse.github.io/dMod2/articles/methods-trust.html#bfgs-update), positive definite | value, gradient |
| `"sr1"` | [symmetric rank-one update](https://dmodverse.github.io/dMod2/articles/methods-trust.html#sr1-update), possibly indefinite | value, gradient |

The default is the hybrid method of Fides
[\[2\]](#ref-froehlich2022fides): Gauss-Newton until the radius has
remained unchanged for 20 iterations, followed by BFGS. `"exact"`
requires a chain built with `derivMode = "forward-forward"` or
`"forward-reverse"`
([Sensitivities](https://dmodverse.github.io/dMod2/articles/guide-sensitivities.md)).
The [structured secant
updates](https://dmodverse.github.io/dMod2/articles/methods-trust.html#structured-secant-updates)
add a secant-based correction to the Gauss-Newton Hessian. `qnControl`
specifies the settings of the quasi-Newton updates, such as the [seed
and
memory](https://dmodverse.github.io/dMod2/articles/methods-trust.html#seed-and-memory).

On the Oppelt model, the exact Hessian yields the highest number of
converged fits, whereas Gauss-Newton followed by BFGS on the reverse
gradient requires the least computation time per fit that attains the
best value ([Methods \> Comparison on the Oppelt
model](https://dmodverse.github.io/dMod2/articles/methods-trust.html#comparison-on-the-oppelt-model)).

### Hessian phases and reverse sweep

`phases` applies several Hessian sources in sequence ([Hessian
phases](https://dmodverse.github.io/dMod2/articles/methods-trust.html#hessian-phases)).
The transition to the next phase occurs on termination by a criterion
other than `"gradient"`, on `iterlim`, or after `radiusStall` iterations
with unchanged radius.

``` r

fit <- trust(obj, best, fixed = gauge, tolControl = tolerances,
             phases = list(list(hessianMethod = "gn"), list(hessianMethod = "sr1")))
fit[c("phaseIterations", "evalBySource", "nSwitch", "stopReason")]
```

`sweep = "reverse"` computes the gradient of a quasi-Newton phase by one
[backward
sweep](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#reverse-sweep),
for models built with `derivMode = c("forward", "reverse")`. This is the
default for a `"bfgs"` or `"sr1"` phase.

### Sparse Hessians

`sparse = TRUE` uses [sparse Cholesky
factors](https://dmodverse.github.io/dMod2/articles/methods-trust.html#sparse-hessians).
This setting is intended for problems with many parameters that each
affect few conditions, and yields the same fit as the dense path. With
`"auto"` (default), sparse factors are used from 100 parameters on if
they reduce the cost of a step.

## Single fit

`onefit.R` performs a single fit from a start drawn with standard
deviation 0.5 around the best fit. The result is loaded from
`Results/onefit.rds`:

``` r

# the start drawn with standard deviation 0.5 around the best fit, and drawn again where the
# model cannot be evaluated
best <- as.parvec(readRDS("Results/fits.rds"))
set.seed(1)
fit <- mstrust(obj, best, fixed = gauge, sd = 0.5, fits = 1, rinit = 0.1, rmax = 10,
               iterlim = 1000, tolControl = tolerances)[[1]]
```

``` r

fit <- readRDS("Results/onefit.rds")
fit[c("value", "converged", "iterations", "stopReason")]
#> $value
#> [1] -488.6772
#> 
#> $converged
#> [1] TRUE
#> 
#> $iterations
#> [1] 51
#> 
#> $stopReason
#> [1] "fvalue"
```

## Multistart fitting

[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md)
performs fits from multiple starts (multistart);
[`as.parframe()`](https://dmodverse.github.io/dMod2/reference/as.parframe.md)
sorts the fits by objective value. In `fit.R`, 200 starts are drawn from
the prior of [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.html#likelihood-and-prior):

``` r

# 200 fits from starts drawn from the prior; a start at which the model cannot be evaluated is
# replaced by the next draw. helix.R runs the same fits as 100 array tasks of 2 fits each.
free <- setdiff(names(mu), names(gauge))
set.seed(1)
fits <- mstrust(obj, mu[free], fixed = gauge, sd = sigma[free], fits = 200, iterlim = 1000,
                tolControl = tolerances, cores = getOption("dMod2.cores")) |>
  as.parframe()
```

Further arguments are passed by name to
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md), the
sampler or the objective. With
[`set.seed()`](https://rdrr.io/r/base/Random.html), a run is
reproducible for any value of `cores`. `samplefun` specifies the
distribution of the starts, `startFromCenter = TRUE` starts the first
fit at `center`, and `output = TRUE` writes the fits to `resultPath`
during the run.
[`msParframe()`](https://dmodverse.github.io/dMod2/reference/msParframe.md)
generates shareable starts;
[`load.parlist()`](https://dmodverse.github.io/dMod2/reference/load.parlist.md)
reads the fits of a running or aborted run. The fits of `fit.R` ([Remote
computing](https://dmodverse.github.io/dMod2/articles/guide-remote-computing.md))
are loaded from `Results/fits.rds`:

``` r

library(ggplot2)
fits <- readRDS("Results/fits.rds")
best <- as.parvec(fits)
```

``` r

c(fits = nrow(fits), converged = sum(fits$converged), best = min(fits$value),
  withinOne = sum(fits$value < min(fits$value) + 1))
#>      fits converged      best withinOne 
#>  200.0000  187.0000 -488.6774   15.0000
```

The values of all fits are plotted in ascending order, those more than
400 above the best at the upper edge. Each
[plateau](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-plateau)
corresponds to a local optimum:

``` r

plotValues(fits) +
  ggplot2::scale_y_continuous(limits = c(NA, min(fits$value) + 400), oob = scales::oob_squish_any)
```

![](guide-optimization_files/figure-html/unnamed-chunk-7-1.png)

Only parameters that differ by more than 0.5 between the plateaus within
5 of the best value are plotted:

``` r

pl <- plotPars(fits, value < min(value) + 5)
med <- with(pl$data, tapply(parvalue, list(name, step), median))
differ <- rownames(med)[apply(med, 1, function(m) diff(range(m, na.rm = TRUE))) > 0.5]
pl$data <- subset(pl$data, name %in% differ)
```

``` r

pl +
  coord_flip() +
  scale_x_discrete(limits = rev) +
  guides(x = guide_axis()) +
  labs(x = NULL, y = "log value", color = "plateau")
```

![](guide-optimization_files/figure-html/unnamed-chunk-9-1.png)

## L1 penalties

[`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md) adds
the L1 penalty \\\sum_i \lambda_i \lvert \theta_i - \mu_i \rvert\\ for
the parameters named in `mu`; a scan over `lambda` selects the
parameters that differ from the reference. `one.sided`, `gate` and
`fuse` modify the penalty ([Methods \> L1
penalties](https://dmodverse.github.io/dMod2/articles/methods-trust.html#l1-penalties)).

Multiple shooting for oscillating or spiking systems is described in
[Methods \> Multiple
shooting](https://dmodverse.github.io/dMod2/articles/methods-multiple-shooting.md).

Reference:
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md),
[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md),
[`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md),
[`msParframe()`](https://dmodverse.github.io/dMod2/reference/msParframe.md),
[`as.parframe()`](https://dmodverse.github.io/dMod2/reference/as.parframe.md),
[`load.parlist()`](https://dmodverse.github.io/dMod2/reference/load.parlist.md),
[`plotValues()`](https://dmodverse.github.io/dMod2/reference/plotValues.md),
[`plotPars()`](https://dmodverse.github.io/dMod2/reference/plotPars.md),
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md)

[← 3.
Sensitivities](https://dmodverse.github.io/dMod2/articles/guide-sensitivities.md)
\| [5. Profile likelihood
→](https://dmodverse.github.io/dMod2/articles/guide-profiles.md)

## References

\[1\]

D. Kaschek, W. Mader, M. Fehling-Kaschek, M. Rosenblatt, and J. Timmer,
“Dynamic modeling, parameter estimation, and uncertainty analysis in R,”
*Journal of Statistical Software*, vol. 88, no. 10, pp. 1–32, 2019, doi:
[10.18637/jss.v088.i10](https://doi.org/10.18637/jss.v088.i10).

\[2\]

F. Fröhlich and P. K. Sorger, “Fides: Reliable trust-region optimization
for parameter estimation of ODE models,” *PLOS Computational Biology*,
vol. 18, no. 7, p. e1010322, 2022, doi:
[10.1371/journal.pcbi.1010322](https://doi.org/10.1371/journal.pcbi.1010322).
