# 7. Nonlinear mixed-effects models

A mixed-effects model expresses each individual parameter as the sum of
a population value and a random deviation. The deviations are integrated
out of the
[likelihood](https://dmodverse.github.io/dMod2/articles/methods-objective.html#def-likelihood).
[Random
effects](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-random-effect)
are declared in the `parfn`;
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) fits the
model. The example is a theophylline data set of twelve subjects with
one oral dose each.

``` r

library(dMod2)
options(dMod2.outdir = file.path(tempdir(), "guide-mixed-effects"))
dir.create(getOption("dMod2.outdir"), showWarnings = FALSE)
```

## Pharmacokinetic model

The model consists of a depot and a central compartment of volume \\V\\
with clearance \\\mathrm{Cl}\\ (volume per time).

``` r

reactions <- eqnlist() |>
  assignCompartment(Ag = "depot") |>
  assignCompartment(Cc = "central", volume = "V") |>
  setCompartmentVolume(unit = "1") |>
  addReaction("Ag", "Cc", "Ka * Ag", "absorption") |>
  addReaction("Cc", "", "Cl * Cc", "elimination", rateCompartment = "unit")
as.eqnvec(reactions)
#> Idx Inner <- Outer
#>   1    Ag <- -1*(Ka*Ag)
#>   2    Cc <- 1*(Ka*Ag)*(1/V)-1*(Cl*Cc)*(1/V)
```

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) requires
second derivatives. The model is therefore built with a `derivMode` that
includes `"forward-forward"` and the forward-over-reverse directions.

``` r

dm <- c("forward", "reverse", "forward-forward", "forward-reverse")
x <- Xs(odemodel(reactions, modelname = "theo", compile = FALSE, derivMode = dm))
g <- Y(c(cp = "Cc"), x, modelname = "theo_g", compile = FALSE, derivMode = dm)
e <- Y(c(cp = "sigma"), g, attachInput = FALSE, modelname = "theo_e", compile = FALSE,
       derivMode = dm)
```

## Theophylline data

Each subject is one condition; the condition table contains the dose in
mg and the body weight.

``` r

data(Theoph, package = "datasets")
Theoph$Subject <- as.character(Theoph$Subject)
data <- as.datalist(data.frame(name = "cp", time = Theoph$Time, value = Theoph$conc, sigma = NA_real_,
                               condition = Theoph$Subject))
subjects <- sort(unique(Theoph$Subject))
table <- data.frame(ID = subjects, dose = tapply(Theoph$Dose * Theoph$Wt, Theoph$Subject, `[`, 1)[subjects],
                    weight = tapply(Theoph$Wt, Theoph$Subject, `[`, 1)[subjects], row.names = subjects)
```

``` r

head(table)
#>    ID    dose weight
#> 1   1 319.992   79.6
#> 10 10 320.100   58.2
#> 11 11 319.800   65.0
#> 12 12 320.650   60.5
#> 2   2 318.560   72.4
#> 3   3 319.365   70.5
plotData(data) +
  ggplot2::labs(x = "time [h]", y = "concentration [mg/L]", color = "Subject")
```

![](guide-nlme_files/figure-html/unnamed-chunk-2-1.png)

## Random-effect formulas

[`define()`](https://dmodverse.github.io/dMod2/reference/define.md)
initializes the transformation as in [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.md),
[`branch()`](https://dmodverse.github.io/dMod2/reference/define.md)
replicates it per table row, and
[`insert()`](https://dmodverse.github.io/dMod2/reference/define.md) sets
dose, initial values and log parameters. Effect formulas in lme4
notation specify the linear predictors:

``` r

trafo <- eqnvec() |>
  define("x <- x", x = c("Ka", "V", "Cl", "Ag", "Cc", "sigma")) |>
  branch(table = table) |>
  insert("Ag <- dose", dose = dose) |>
  insert("Cc <- 0") |>
  insert("x <- exp(x)", x = c("Ka", "V", "Cl", "sigma")) |>
  insert(Ka + V + Cl ~ 1 + (1 | ID))
p <- P(trafo, method = "explicit", modelname = "theo_p", compile = FALSE, derivMode = dm)
compile(x, g, e, p, output = "theo", cores = 6)
random <- randomEffects(p)
random
#> Random effects: 3 terms over ID
#>   block 1 (normal, ID): eta_Ka
#>   block 2 (normal, ID): eta_V
#>   block 3 (normal, ID): eta_Cl
#>   fixed effects: Ka, V, Cl
```

The formula is applied after the log transformation: \\\log
\mathrm{Cl}\_i = \mathrm{Cl} + \eta\_{\mathrm{Cl},i}\\,
\\\eta\_{\mathrm{Cl},i} \sim \mathcal{N}(0, \omega\_{\mathrm{Cl}}^2)\\.
Further forms:

- `Cl ~ 1 + (1 | ID)`: random intercept per subject.
- `Cl ~ 1 + logWeight + (1 | ID)`: a covariate, [fixed
  effect](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-fixed-effect)
  `Cl_logWeight` on a table column.
- `Ka + Cl ~ 1 + (1 | p | ID)`: random effects of `Ka` and `Cl`
  correlated (same ID `p`).
- `Cl ~ 1 + wt + (1 + dose | p | ID)`: a covariate and a random slope,
  correlated with the intercept.
- `Cl ~ 1 + (1 | ID) + (1 | ID:OCC)`: variability between subjects and
  between occasions.
- `Cl ~ 1 + (1 | gr(ID, dist = spikeSlab()))`:
  [spike-and-slab](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-spike-and-slab)
  instead of normal random effects.

Conditions of one
[group](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-group)
share the group random effects. The random effects of one ID form a
[block](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-block)
with full covariance. The parameters `omega_<a>_<b>` are the entries of
the Cholesky factor of the block, with the diagonal on log scale.
Spike-and-slab and Dirichlet-process random effects are described in
[Sparse
deviations](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.md).

## Marginal likelihood

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) maximizes
the marginal likelihood of fixed effects, \\\Omega\\ and [error
parameters](https://dmodverse.github.io/dMod2/articles/methods-objective.html#def-error-parameters)
with the random effects integrated out. The data term is
`normL2(data, g * x * p, errmodel = e)`, or `normT(..., df = 4)` for
Student-t residuals; the prior is constructed from `randomEffects(p)`.
The argument `method` selects the algorithm:

| method | use | reported \\-2 \log L\\ |
|----|----|----|
| `"focei"` | default, fast, Laplace’s approximation at the [modes](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#def-mode) | Laplace |
| `"quadrature"` | skewed [posteriors](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-posterior), few random effects per group | quadrature |
| `"laplaceEM"` | EM on the Laplace approximation | quadrature |
| `"saem"` | many random effects per group, non-Gaussian posteriors | quadrature |

In the following, \\K\\ denotes the number of random effects of a group.
The derivations are given in [Methods \> Marginal
likelihood](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#marginal-likelihood)
and [Methods \> EM
algorithm](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#em-algorithm).

## First-order conditional estimation (FOCEI)

FOCEI applies Laplace’s approximation at the mode of each group
([Methods \>
FOCEI](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#focei)).

### FOCEI fit

`init` contains the initial values of all parameters except random
effects and effect-formula coefficients, which are initialized at 0.
Standard deviations are initialized at `control$sd`.

``` r

init <- c(Ka = 0, V = 3, Cl = 0.7, sigma = log(0.5))
fit <- em(obj = normL2(data, g * x * p, errmodel = e), random = random, init = init, verbose = FALSE)
summary(fit)
```

The fit is loaded from `results/guide-nlme.rds`, which is computed by
`results/guide-nlme.R`.

    #> EM summary (focei): -2 log L 359.403232, converged TRUE, 10 iterations
    #>   without the 2 pi constant of the data (NONMEM OBJ): 116.803459
    #> 
    #> Parameters:
    #>             estimate      se rsePct
    #> Ka            0.4639 0.19150 41.290
    #> V             3.4600 0.04700  1.358
    #> Cl            1.0120 0.08320  8.220
    #> sigma        -0.3647 0.07124 19.540
    #> omega_Ka_Ka  -0.4552 0.23380 51.360
    #> omega_V_V    -1.9770 0.28860 14.600
    #> omega_Cl_Cl  -1.3360 0.24810 18.570
    #> 
    #> Random effects:
    #>  type eta1 eta2 estimate      se
    #>    sd   Ka   Ka   0.6343 0.14830
    #>    sd    V    V   0.1384 0.03995
    #>    sd   Cl   Cl   0.2629 0.06521
    #> 
    #> Shrinkage: eta_Ka = 0.018, eta_V = 0.103, eta_Cl = 0.039

In this model, the parameters `omega_*` are log standard deviations. A
shrinkage close to 1 indicates that the data of a subject have little
influence on the individual parameter.

`value` is [\\-2 \log
L\\](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-minus-2-log-l);
`valueNonmem` is comparable to the NONMEM `OBJ` (`NA` for
[`normT()`](https://dmodverse.github.io/dMod2/reference/normT.md)). The
fit object contains `Omega`, `omega`, `random`, `etaModes`, `etaSE` and
`shrinkage`. The available methods are
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html) (Wald or
`method = "profile"`),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html) and the plot
functions described below.

`control$trustControl` configures the outer optimization,
`control$innerControl` that of the modes; both use [trust
regions](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-trust-region).
`control$sd` initializes the standard deviations not specified in
`init`, and `fixed` fixes parameters to given values. The error of the
ODE solver must be smaller than the tolerances. Parallelization by
`em(cores = )` is described in [Remote
computing](https://dmodverse.github.io/dMod2/articles/guide-remote-computing.html#threads-and-processes).

## Adaptive sparse-grid quadrature

`method = "quadrature"` starts from the FOCEI fit and integrates on a
[sparse
grid](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-sparse-grid)
around each group mode;
[level](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-level)
\\K\\ is equivalent to Laplace’s approximation. A certificate flags
groups whose posterior is not resolved by the grid ([Methods \> Adaptive
sparse-grid
quadrature](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#adaptive-sparse-grid-quadrature)).

| entry of `control$quadrature` | default | controls |
|----|----|----|
| `tol` | `0.1` | allowed error of \\-2 \log L\\ of the grids, split over groups |
| `maxLevel`, `maxNodes` | `K + 8`, `1000` | highest level, evaluated nodes per group |
| `maxRecenter` | `5` | moves of a grid to the posterior mean and covariance |
| `tolDecrement` | `1e-4` | [Newton decrement](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-newton-decrement) that terminates the fit |

The fit object contains `stageTrace`, which is plotted by
`plotTrace(fit)`, `etaCov` (posterior covariance per group) and
`certificate`.

## Laplace EM

`method = "laplaceEM"` performs expectation conditional maximization on
the Laplace approximation and does not compute a certificate.
Termination is controlled by `epsECM` and `maxECM` of
`control$quadrature` ([Methods \> Laplace
EM](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#laplace-em)).

## Stochastic approximation EM (SAEM)

`method = "saem"` samples the random effects from the posterior,
averages over iterations after a burn-in and concludes with Newton steps
on the averaged score ([Methods \>
SAEM](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#saem)).
A fit is reproducible with
[`set.seed()`](https://rdrr.io/r/base/Random.html).

| entry of `control$saem` | default | controls |
|----|----|----|
| `nBurnin`, `nEM` | `200`, `300` | maximum number of burn-in and averaging iterations |
| `window` | `25` | iterations of the drift test that terminates the burn-in |
| `mcTol` | `0.05` | Monte Carlo increase of \\-2 \log L\\ that terminates the fit |

With normal random effects, `"laplaceEM"` and `"saem"` report the value
of the adaptive quadrature at the estimate. The quadrature is controlled
by `tol`, `maxLevel` and `maxNodes` of `control$quadrature`.

## Comparison of methods

The four methods are applied from the same start:

``` r

obj <- normL2(data, g * x * p, errmodel = e)
set.seed(1)
fits <- list(focei = fit,
             quadrature = em(obj, random, init, method = "quadrature", verbose = FALSE),
             saem = em(obj, random, init, method = "saem", verbose = FALSE))
round(sapply(fits, function(f) c(f$argument[names(fit$argument)], minus2logL = f$value)), 3)
```

``` r

laplaceEM <- em(obj, random, init, method = "laplaceEM", verbose = FALSE)
round(c(laplaceEM$argument[names(fit$argument)], minus2logL = laplaceEM$value), 3)
```

    #>               focei quadrature laplaceEM    saem
    #> Ka            0.464      0.458     0.459   0.469
    #> V             3.460      3.452     3.453   3.458
    #> Cl            1.012      1.012     1.008   1.010
    #> sigma        -0.365     -0.364    -0.357  -0.358
    #> omega_Ka_Ka  -0.455     -0.454    -0.475  -0.447
    #> omega_V_V    -1.977     -2.002    -2.000  -1.956
    #> omega_Cl_Cl  -1.336     -1.325    -1.330  -1.341
    #> minus2logL  359.403    360.728   360.754 360.766

The estimates agree within their standard errors. The FOCEI value can be
lower than the quadrature value, since Laplace’s method does not provide
a bound.

Each row of the stage trace corresponds to one reconstruction of the
grids. The fit terminates once `decrement` is below `tolDecrement`:

``` r

fits$quadrature$stageTrace[, c("level", "OFV", "decrement", "resolution", "maxLevel", "nodes")]
#>   level      OFV    decrement resolution maxLevel nodes
#> 1     4 360.7604 3.463276e-02 0.05815338        6   204
#> 2     4 360.7278 1.164749e-03 0.05915279        6   228
#> 3     4 360.7283 3.392903e-06 0.06038033        6   228
head(fits$quadrature$certificate[, c("group", "level", "quadrature", "importance", "se", "khat", "flag")], 3)
#>   group level quadrature importance         se        khat  flag
#> 1     1     6   32.88605   32.86819 0.02044155 -0.29610532 FALSE
#> 2    10     6   28.04787   28.02989 0.02000079 -0.06103365 FALSE
#> 3    11     6   23.75106   23.74374 0.02139247  0.10280543 FALSE
```

No group is flagged.

## Model diagnostics

The individual prediction (IPRED) is evaluated with the random effects
at the modes, the population prediction (PRED) with random effects 0:

``` r

plotCombined(fit, ncol = 4) +
  ggplot2::labs(x = "time [h]", y = "concentration [mg/L]") +
  ggplot2::theme(aspect.ratio = 1)
```

![](guide-nlme_files/figure-html/unnamed-chunk-7-1.png)

Conditional weighted residuals (CWRES) are based on a linearization
around the modes; normalized prediction distribution errors (NPDE) are
computed from simulations. Both should follow a standard normal
distribution.

``` r

plotResiduals(fit, type = c("CWRES", "NPDE"), nsim = 200, seed = 1) +
  ggplot2::theme(aspect.ratio = 1)
```

![](guide-nlme_files/figure-html/unnamed-chunk-8-1.png)

The visual predictive check compares the 5th, 50th and 95th percentiles
of the readings per time bin with the prediction intervals of the same
percentiles of data simulated from the fit:

``` r

plotVPC(fit, nsim = 200, bins = 8, seed = 1)
```

![](guide-nlme_files/figure-html/unnamed-chunk-9-1.png)

Conditional draws of the random effects are compared with the fitted
\\\mathcal{N}(0, \Omega\_{kk})\\:

``` r

plotRandomEffects(fit)
```

![](guide-nlme_files/figure-html/unnamed-chunk-10-1.png)

The random effects can also be plotted against a covariate:

``` r

plotRandomEffects(fit, covariates = table["weight"]) + ggplot2::theme(aspect.ratio = 1)
```

![](guide-nlme_files/figure-html/unnamed-chunk-11-1.png)

## Covariate effects

Body weight is included as a fixed effect on a table column, centered on
log scale:

``` r

table$logWeight <- log(table$weight / 70)
trafo2 <- eqnvec() |>
  define("x <- x", x = c("Ka", "V", "Cl", "Ag", "Cc", "sigma")) |>
  branch(table = table) |>
  insert("Ag <- dose", dose = dose) |>
  insert("Cc <- 0") |>
  insert("x <- exp(x)", x = c("Ka", "V", "Cl", "sigma")) |>
  insert(Ka + V ~ 1 + (1 | ID)) |>
  insert(Cl ~ 1 + logWeight + (1 | ID))
p2 <- P(trafo2, method = "explicit", modelname = "theo_p2", compile = FALSE, derivMode = dm)
compile(p2, output = "theo2", cores = 6)
fit2 <- em(normL2(data, g * x * p2, errmodel = e), randomEffects(p2), init, verbose = FALSE)
comparison <- anova(fit, fit2)
comparison
```

    #>   model npar    value      AIC      BIC     chisq df         p
    #> 1     1    7 359.4032 373.4032 393.5828        NA NA        NA
    #> 2     2    8 358.6210 374.6210 397.6834 0.7822652  1 0.3764493

[`anova()`](https://rdrr.io/r/stats/anova.html) compares nested fits by
a likelihood ratio test. Including body weight reduces \\-2 \log L\\ by
0.78, with a p-value of 0.38; the simpler model is retained.

## Nested and crossed groups

Nested groupings (occasions within subjects) and crossed groupings
(patients and centers) are specified by further formula terms. The
integration is performed per connected component of the conditions.
Nested groupings are supported by every method of
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md), crossed
groupings by FOCEI. The [pharmacometrics
project](https://github.com/dModverse/dMod2/tree/master/examples/pharmacometrics)
models mavoglurant with between-occasion variability:

``` r

insert(trafo, Cl ~ 1 + (1 | ID) + (1 | ID:OCC))
```

## Multistart optimization

[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md) runs
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) from `fits`
starts. The first start is `init`; the others are perturbed with
standard deviation `sd`. The function returns the best fit and lists all
starts in `$multistart`. The script `theophyllineMultistart.R` of the
project `pharmacometrics` performs 200 starts each for FOCEI, quadrature
and SAEM; the result is loaded from `Results/multistart.rds` of the
project.

``` r

# 200 starts per method, from the same draws, each run to the end; SAEM with up to 500 burn-in and
# 1000 averaging iterations
methods <- c(FOCEI = "focei", quadrature = "quadrature", SAEM = "saem")
controls <- list(FOCEI = list(), quadrature = list(), SAEM = list(saem = list(nBurnin = 500, nEM = 1000)))
ms <- lapply(names(methods), function(m) {
  set.seed(1)
  seconds <- system.time(fit <- msem(obj, random, init, method = methods[[m]], fits = 200, sd = 1,
                                     control = controls[[m]], cores = cores))[["elapsed"]]
  fit$seconds <- seconds
  fit
})
names(ms) <- names(methods)
```

``` r

plotValues(saved$multistart["FOCEI"], pseudoLog = wide)
```

![](guide-nlme_files/figure-html/unnamed-chunk-15-1.png)

Quadrature and SAEM report the same quadrature value of \\-2 \log L\\,
whereas FOCEI reports a different approximation. Only the former two are
therefore displayed on a common axis:

``` r

plotValues(saved$multistart[c("quadrature", "SAEM")], pseudoLog = wide)
```

![](guide-nlme_files/figure-html/unnamed-chunk-16-1.png)

All three methods identify the same two optima. About 21 of 200 starts
per method converge to the lower optimum, the flip-flop solution:

``` r

flipflop <- saved$best$FOCEI
signif(rbind(fit = c(exp(fit$argument[c("Ka", "V", "Cl")]), minus2logL = fit$value),
             flipflop = c(exp(flipflop[c("Ka", "V", "Cl")]),
                          minus2logL = min(saved$multistart$FOCEI$value, na.rm = TRUE))), 4)
#>               Ka      V    Cl minus2logL
#> fit      1.59000 31.810 2.752      359.4
#> flipflop 0.08483  1.682 2.724      352.9
```

With one oral dose, the roles of absorption and elimination can be
interchanged: absorption becomes the slow step, the volume decreases to
1.7 L and the `Ka` random effect vanishes. The FOCEI value of the
flip-flop solution is lower by 6.5. However, theophylline distributes in
the body water, about 0.5 L/kg; a prior on `V` selects the upper
plateau.

### Zero variance components

A variance that converges to 0 is returned as 0 and listed in
`fit$boundary`. `control$boundary` (default 0.1) is the accepted
increase of \\-2 \log L\\; `FALSE` disables the procedure ([Methods \>
Zero variance
components](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#variance-at-the-boundary)).
On the lower plateau, every method sets the `Ka` variance to 0. The
number of starts with this result is:

``` r

sapply(saved$multistart, function(t) sum(t$boundary == "omega_Ka_Ka"))
#>      FOCEI quadrature       SAEM 
#>         22         22         20
```

`theophyllineMultistart.R` refits the best fit of each method (`from`)
by every other method (`by`):

``` r

saved$cross
#>         from         by    value converged         Ka        V
#> 1      FOCEI      FOCEI 352.9344      TRUE 0.08483003 1.682220
#> 2      FOCEI quadrature 354.4873      TRUE 0.08483007 1.682226
#> 3      FOCEI       SAEM 354.4923      TRUE 0.08478007 1.668832
#> 4 quadrature      FOCEI 352.9344      TRUE 0.08483003 1.682220
#> 5 quadrature quadrature 354.4873      TRUE 0.08483007 1.682226
#> 6 quadrature       SAEM 354.5529      TRUE 0.08415790 1.663527
#> 7       SAEM      FOCEI 352.9344      TRUE 0.08483004 1.682221
#> 8       SAEM quadrature 354.4873      TRUE 0.08483007 1.682226
#> 9       SAEM       SAEM 354.4944      TRUE 0.08478436 1.667718
```

The estimates agree. The FOCEI value is lower than the quadrature value
by about 1.6. Values of different fits are therefore comparable only if
they are computed by the same method.

[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md) draws
all starts and seeds before the fits are distributed over `cores`. A run
is therefore reproducible with
[`set.seed()`](https://rdrr.io/r/base/Random.html).

Reference:
[`randomEffects()`](https://dmodverse.github.io/dMod2/reference/randomEffects.md),
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md),
[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md),
[`anova()`](https://rdrr.io/r/stats/anova.html),
[`plotResiduals()`](https://dmodverse.github.io/dMod2/reference/plotResiduals.md),
[`plotVPC()`](https://dmodverse.github.io/dMod2/reference/plotVPC.md),
[`plotRandomEffects()`](https://dmodverse.github.io/dMod2/reference/plotRandomEffects.md),
[`plotTrace()`](https://dmodverse.github.io/dMod2/reference/plotTrace.md),
[`plotValues()`](https://dmodverse.github.io/dMod2/reference/plotValues.md)

[← 6. Prediction
uncertainty](https://dmodverse.github.io/dMod2/articles/guide-prediction-uncertainty.md)
\| [8. Sparse deviations
→](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.md)

## References
