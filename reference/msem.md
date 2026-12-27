# Multistart mixed-effects fit

Runs [`em()`](https://dmodverse.github.io/dMod2/reference/em.md) from
`fits` starts, the first at `init`, the others perturbed by normal noise
of standard deviation `sd` (on the log scale for concentrations and slab
standard deviations, on the logit scale for slab probabilities), and
returns the best fit. With the burn-in of spike-and-slab random effects
at `start = "random"`, each attempt also draws the start subset;
[`set.seed()`](https://rdrr.io/r/base/Random.html) reproduces the
starts.

## Usage

``` r
msem(
  obj,
  random,
  init = NULL,
  fixed = NULL,
  method = c("focei", "quadrature", "laplaceEM", "saem"),
  control = list(),
  fits = 20L,
  cores = 1L,
  sd = 0.5,
  verbose = FALSE,
  sparse = "auto",
  retry = TRUE,
  nTries = 10L,
  keepFits = FALSE,
  which = NULL
)
```

## Arguments

- obj:

  Objective of the data,
  [`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md) or
  [`normT()`](https://dmodverse.github.io/dMod2/reference/normT.md) of
  the model `g * x * p`, without terms for the random effects.

- random:

  The random effects,
  [`randomEffects()`](https://dmodverse.github.io/dMod2/reference/randomEffects.md)
  of the parameter transformation or of `p`.

- init:

  Named numeric start values of the parameters of `obj` that are neither
  random effects nor created by the effect formulas (those start at 0).
  Start values may also be given for those and for the hyperparameters:
  `omega_<a>_<a>`, the log of the diagonal entry of the Cholesky factor
  of `Omega` (the log standard deviation of an uncorrelated random
  effect), and `omega_<a>_<b>`, the entry in row `a` and column `b`
  below the diagonal, with `a` and `b` the stems of the random effects
  without `eta_`, as in `omega_cl_cl`; `prob_*` and `tau_*` (spike and
  slab), `concentration_*` and `tau_*` (Dirichlet process), named
  `<kind>_<grouping>` and numbered `_1`, `_2`, ... where a grouping has
  several blocks. An `em` fit as `init` supplies the start: the
  estimates, `fixed` values and random effects of that fit, except those
  set to 0, and with sparse random effects the inner modes.

- fixed:

  Named numeric of parameters held fixed.

- method:

  `"focei"` (default), `"quadrature"`, `"laplaceEM"` or `"saem"`.

- control:

  List of options; other entries are an error.

  `sd`

  :   start of the standard deviations of the random effects, default
      0.3.

  `inner`

  :   `"nested"` (default) computes the modes at every evaluation of the
      outer search; `"sqp"` performs `sqpIterlim` iterations of the
      inner search from the modes predicted along d eta / d theta, with
      value and gradient corrected to first order for the remaining eta
      gradient, until the outer search stops, and then continues with
      the nested search, so that the estimates are those of the nested
      search. Applies to FOCEI and to spike-and-slab and
      Dirichlet-process random effects.

  `innerControl`

  :   the trust region of the modes: `rinit` and `rmax`, the initial and
      largest radius (default 1 and 10); `iterlim`, default 1000, a
      bound attained only where the search of a group does not converge;
      `steptol`, default 1e-8, the Newton step at which the search
      stops; `mtol`, default 1e-12, the predicted change of -2 log L,
      relative to -2 log L, at which a step on the boundary of the
      region terminates the search; `eigenFloorRelative`, default 1e-10,
      the floor of the eigenvalues of the inner Hessian relative to
      their mean (one grouping); `sqpIterlim`, default 2, the inner
      iterations per evaluation with `inner = "sqp"`. With
      spike-and-slab and Dirichlet-process random effects only
      `sqpIterlim` applies. Other entries are an error.

  `trustControl`

  :   the outer trust region; the search stops where the predicted
      change of -2 log L is below `mtol`, default 1e-5. A run of FOCEI
      of one grouping that stagnates counts as converged where the full
      Newton step predicts at most `sqrt(mtol)`. Accepts `ftol`, `mtol`,
      `gtol` and `xtol` flat or in `tolControl`. With random effects
      over several groupings the outer search is
      [`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md),
      and every argument of
      [`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)
      is accepted, including `hessianMethod`, `phases` and `qnControl`;
      FOCEI of one grouping uses `rinit`, `rmax`, `iterlim`, `ftol` and
      `mtol`. Other entries are an error.

  `secondOrderCorrection`

  :   the derivative of the volume term, default `TRUE`.

  `derivMode`

  :   computation of the second derivatives of the volume term in FOCEI:
      `"forward-reverse"` (default), sweeps for models built with
      `derivMode = c("reverse", "forward-reverse")`, or
      `"forward-forward"`, the second-order sensitivities of models
      built with `derivMode = "forward-forward"`. If the model lacks the
      requested mode, the other one is used, with a message. Quadrature,
      SAEM and Laplace-EM use the same modes for the Hessian of the data
      at the nodes; by default `"forward-reverse"` for four or more
      parameters that affect the states and are not mu-referenced,
      `"forward-forward"` for fewer, and Gauss-Newton where the model
      has neither.

  `boundary`

  :   the largest increase of -2 log L at which a variance is set to 0,
      default 0.1, `FALSE` for none. With one grouping and several
      blocks, a normal random effect that alone forms a block and whose
      estimated standard deviation is below 0.1 is removed and the fit
      repeated from the estimates; where -2 log L increases by at most
      `boundary`, that fit is returned, with the hyperparameter named in
      `boundary`.

  `quadrature`, `saem`, `sparseFit`

  :   lists of the sections Quadrature, SAEM and Sparse random effects;
      other entries are an error.

- fits:

  Number of starts. Default 20.

- cores:

  Number of fits run in parallel, or `c(fits = , conditions = )` as in
  [`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md):
  fits in parallel and cores inside each fit.

- sd:

  Standard deviation of the perturbation of the starts: one number for
  every parameter, or a vector named by the parameters it perturbs, the
  others retain their start value. Default 0.5.

- verbose:

  Logical. If `TRUE`, print the table of the starts; the fits print no
  progress. Default `FALSE`.

- sparse:

  `"auto"` (default), `TRUE` or `FALSE`: the outer trust region of FOCEI
  over normal random effects on the sparse Gauss-Newton Hessian.
  `"auto"` decides as
  [`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)
  does.

- retry:

  Logical. If `TRUE` (default), a fit that fails with an error, for
  instance at a start where a steady state of
  [`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md) has
  no stable root or in a phase of the sum over subsets
  (`control$sparseFit`), is repeated from a new perturbed start, up to
  `nTries` attempts.

- nTries:

  Maximum number of attempts per start, including the first. Default
  `10`.

- keepFits:

  Logical. If `TRUE`, the result contains `fits`, the fit of every
  start, or the error message of a failed one, without the model; by
  `"quadrature"`, `"saem"` and `"laplaceEM"` only the best fit has the
  Hessian, unless `control$quadrature$hessian` is given. Default
  `FALSE`.

- which:

  Positions of the starts to fit, among the `fits` drawn. `NULL`
  (default) fits all. Tasks of
  [`distributedComputing()`](https://dmodverse.github.io/dMod2/reference/distributedComputing.md)
  that set the same seed and fit disjoint parts fit the starts of one
  call, and [`get()`](https://rdrr.io/r/base/get.html) combines their
  results into one.

## Value

The fit with the smallest `value`, of class `em`, with `multistart`, a
data frame with a row per start:

- `start`:

  the position of the start among the `fits` drawn.

- `value`, `converged`, `iterations`:

  of the fit.

- `gradient`:

  the largest absolute entry of the gradient at the end of the fit, `NA`
  where the fit omits the Hessian at the estimate.

- `tries`:

  the number of attempts.

- `stop`:

  the criterion that terminated the trust region, `"error"` where every
  attempt failed.

- `failures`:

  the reasons for failed evaluations in the trust region, with their
  frequencies.

- `error`, `phase`, `boundary`:

  the error of a failed start, the failed phase of the last attempt, the
  variances the fit set to 0.

- `subset`:

  the random effects in the slab during the burn-in, separated by
  commas.

- `seconds`:

  the time of the fit over all attempts.

- `mcGap`:

  for `"saem"`: the last Monte Carlo gap of the fit, see
  [`em()`](https://dmodverse.github.io/dMod2/reference/em.md).

- the parameters:

  the estimates of the fit, `NA` for a failed start or a variance the
  fit set to 0.

[`plotValues()`](https://dmodverse.github.io/dMod2/reference/plotValues.md)
displays it as a waterfall plot,
[print()](https://dmodverse.github.io/dMod2/reference/print.em.md)
reports the number of starts within 0.1 of the best and of failed and
unconverged starts.

## See also

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md)

## Examples

``` r
# \donttest{
## Theophylline, 12 subjects: one-compartment model with first-order absorption in closed
## form, log parameters with a normal random intercept per subject, additive error
th <- datasets::Theoph
th$Subject <- as.character(th$Subject)
subjects <- unique(th$Subject)
data <- as.datalist(data.frame(name = "y", time = th$Time, value = th$conc, sigma = NA_real_,
                               condition = th$Subject))
## second derivatives forward over reverse, the default of em()
dm <- c("forward", "reverse", "forward-reverse")
x <- Xt()
g <- Y(c(y = "amt * Ka / (V * Ka - Cl) * (exp(-Cl / V * time) - exp(-Ka * time))"),
       states = "time", modelname = "theoph_obs", compile = FALSE, derivMode = dm,
       outdir = tempdir())
#> Overwriting: /tmp/RtmplzC3eK/theoph_obs.cpp
err <- Y(c(y = "sigma_add"), g, attachInput = FALSE, modelname = "theoph_err", compile = FALSE,
         derivMode = dm, outdir = tempdir())
#> Overwriting: /tmp/RtmplzC3eK/theoph_err.cpp
## one condition per subject with the subject dose; the effect formula replaces each log parameter
## by an intercept plus a random effect per subject
doses <- tapply(th$Dose * th$Wt, th$Subject, `[`, 1)[subjects]
trafo <- branch(define(NULL, "x <- x", x = c("Ka", "V", "Cl", "amt", "sigma_add")),
                table = data.frame(ID = subjects, dose = doses, row.names = subjects))
trafo <- insert(trafo, "amt <- dose", dose = dose)
trafo <- insert(trafo, "x <- exp(x)", x = c("Ka", "V", "Cl", "sigma_add"))
p <- P(insert(trafo, Ka + V + Cl ~ 1 + (1 | ID)), method = "explicit", compile = FALSE,
       modelname = "theoph_p", derivMode = dm, outdir = tempdir())
compile(g, err, p, output = tempfile("theoph"))
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC]
#> reusing 14 unchanged object(s)
obj <- normL2(data, g * x * p, errmodel = err)
init <- c(Ka = 0, V = 3, Cl = 0.7, sigma_add = log(0.5))

## four starts: the first at init, the others perturbed
best <- msem(obj, randomEffects(p), init = init, fits = 4)
best$multistart
#>   start    value converged iterations    gradient tries     stop failures error
#> 1     1 359.4032      TRUE         10 0.002975526     1 preddiff           <NA>
#> 2     2 359.4032      TRUE         11 0.002859698     1 preddiff           <NA>
#> 3     3 359.4032      TRUE         14 0.000496391     1 preddiff           <NA>
#> 4     4 359.4032      TRUE         11 0.001513915     1 preddiff           <NA>
#>   phase subset boundary seconds        Ka        V       Cl  sigma_add
#> 1    NA   <NA>            0.179 0.4638825 3.459748 1.012157 -0.3647014
#> 2    NA   <NA>            0.111 0.4638898 3.459743 1.012157 -0.3647005
#> 3    NA   <NA>            0.173 0.4638857 3.459745 1.012157 -0.3646948
#> 4    NA   <NA>            0.117 0.4638785 3.459744 1.012159 -0.3646891
#>   omega_Ka_Ka omega_V_V omega_Cl_Cl
#> 1  -0.4552240 -1.977427   -1.336115
#> 2  -0.4551897 -1.977524   -1.336107
#> 3  -0.4551991 -1.977481   -1.336120
#> 4  -0.4552465 -1.977476   -1.336133
plotValues(best)

# }
if (FALSE) { # \dontrun{
## 20 starts, four fits at a time
best <- msem(obj, randomEffects(p), init = init, fits = 20, cores = c(fits = 4, conditions = 1))
plotValues(best)
} # }
```
