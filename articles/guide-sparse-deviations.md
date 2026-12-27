# 8. Sparse deviations

Oppelt et al. [\[1\]](#ref-oppelt2018model) also measured the TNFα
response of HepG2 cells under diclofenac (DCF). The aim of the analysis
is to identify the rate constants altered by DCF. The publication
selected differences by an L1 scan and a likelihood ratio test
[\[2\]](#ref-steiert2016l1). This chapter repeats the scan and addresses
the same question with
[spike-and-slab](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-spike-and-slab)
random effects. It then describes the sparse random-effect distributions
and the results reported by their fits. The model is the reduced one of
[Profile
likelihood](https://dmodverse.github.io/dMod2/articles/guide-profiles.md);
random effects and
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md): [Nonlinear
mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md);
derivations: [Methods \> Sparsity
priors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.md).
The fits were computed by `Scripts/dcf.R` and are loaded in this
chapter.

## Data and model

The data comprise TNFα-stimulated cells of the first blot scale, without
(`TNF_none`) and with DCF (`TNF_DCF`).

``` r

# the TNFα-stimulated cells of the first blot scale, without compound and with DCF
cellsDCF <- subset(raw, cell == "HepG2" & scale == 1 & treatment == "TNF" & compound %in% c("no", "DCF"))
cellsDCF$compound[cellsDCF$compound == "no"] <- NA
cellsDCF$condition <- ifelse(is.na(cellsDCF$compound), "TNF_none", "TNF_DCF")
dataDCF <- as.datalist(cellsDCF[c("name", "time", "value", "sigma", "condition", "treatment", "compound")],
                       splitBy = "condition", keepCovariates = c("treatment", "compound"))
```

Under DCF, the logarithm of an estimated rate constant \\k\\ is \\\log
k + \Delta_k\\, for 24 rate constants, as in the publication. The
formula represents each \\\Delta_k\\ as a [random
effect](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-random-effect)
`eta_<k>_DCF`, which is 0 without compound. The L1 scan treats the same
symbols as parameters:

``` r

pDCF <- P(insert(trafoBase, x ~ 1 + (1 | gr(compound, dist = spikeSlab())), x = ratesDCF),
          method = "explicit", modelname = "oppelt_dcf_par", compile = FALSE, derivMode = dm)
```

Four rate constants affect the observables only through the product with
a partner: `uptake` with `act_Ikk_by_TNF`, `prod_Ikb` with
`prod_mIkb_by_nNfk`, `build_RnaA20` with `build_A20`, and `split_NfkIkb`
with `eta_split_pNfkpIkb`. The reduced model fixes these four as gauge
([Symmetries](https://dmodverse.github.io/dMod2/articles/guide-symmetries.md)).
Their differences are therefore 0, and both methods use the remaining 20
candidates. The publication penalized all 24 and excluded partners after
the scan.

## L1 scan

The penalty \\\lambda \sum_k \lvert \Delta_k \rvert\\
[\[2\]](#ref-steiert2016l1), [\[3\]](#ref-tibshirani1996regression) is
added to \\-2 \log L\\;
[`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md) sets
differences exactly to 0 ([L1
penalties](https://dmodverse.github.io/dMod2/articles/guide-optimization.html#l1-penalties)).
The scan comprises \\\lambda = 0\\, 31 values from \\10^{-2}\\ to
\\10^4\\ equidistant on the log scale and four additional values just
below 10. For each \\\lambda\\, 1000 fits are started around the reduced
fit, followed by fits started from the best fits of all \\\lambda\\
until no further improvement occurs:

``` r

penalizedDCF <- function(task) {
  fit <- try(trustL1(objDCF, task$start, mu = zeroDCF[changesL1], lambda = task$lambda, rinit = 1,
                     rmax = 10, iterlim = 1000, fixed = c(gaugeReduced, zeroDCF[offL1]),
                     tolControl = tolerances), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  list(lambda = task$lambda, argument = fit$argument,
       value = objDCF(c(fit$argument, zeroDCF[offL1]), fixed = gaugeReduced, deriv = FALSE)$value,
       converged = fit$converged)
}
```

``` r

dcfL1 <- stored("Results/dcfL1.rds", "Scripts/dcf.R", root = ".", envir = new.env())
```

Waterfall plots of the best 200 fits, \\-2 \log L\\ plus penalty, for
six values of \\\lambda\\, where 9.12 is the selected value:

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-5-1.png)

Of at least 1010 fits per \\\lambda\\, 11 to 57 attain the best value
within 0.1, with a median of 43.

Differences as a function of \\\lambda\\ (Fig. 2a of the publication),
with those nonzero at the selected \\\lambda\\ (dashed) in color:

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-7-1.png)

As a function of \\\lambda\\ (Fig. 2b): \\-2 \log L\\ of the data
(black) and with the penalty (red), and the number of nonzero
differences:

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-8-1.png)

The nonzero differences at each \\\lambda\\ are refitted without
penalty, with the others fixed at 0. As in the publication, the selected
value is the largest \\\lambda\\ whose refit is not rejected at \\p \<
0.001\\ by the likelihood ratio test against all 20 candidates.

The refit is rejected for \\\lambda \ge 10\\, with 11 differences and an
increase of \\-2 \log L\\ by 35 relative to the refit with all 20
candidates. In the publication, with 24 candidates, the refit was
rejected for \\\lambda \ge 10\\, with 11 differences and an increase by
34. The selected \\\lambda = 9.12\\ retains 12 differences:
`act_Ikb_by_Ikk`, `act_Ikk_by_TNF`, `act_Nfk_by_Ikk`, `act_pIkk`,
`build_A20`, `degrad_mIkb`, `eta_int_Ikb`, `eta_int_pNfk`,
`eta_split_pNfkpIkb`, `prod_mIkb_by_nNfk`, `shuttle_RnaA20` and
`trigger_iIkk`.

Of the 11 differences at \\\lambda = 10\\, the publication retained
seven as independent [\[1\]](#ref-oppelt2018model): it excluded
`uptake`, `prod_Ikb`, `eta_int_pNfk` and `act_Nfk_by_Ikk` and replaced
`build_A20` by `shuttle_RnaA20`. The table compares a refit with only
these seven differences with the estimates and 95 % intervals of the
publication:

| rate              | value | lower | upper | refit |
|:------------------|------:|------:|------:|------:|
| act_Ikk_by_TNF    | -0.72 | -0.98 | -0.46 | -0.67 |
| trigger_iIkk      |  1.56 |  1.10 |  2.05 |  1.59 |
| act_pIkk          |  0.91 |  0.57 |  1.27 |  1.18 |
| act_Ikb_by_Ikk    | -0.94 | -1.66 | -0.45 | -0.05 |
| prod_mIkb_by_nNfk | -0.83 | -0.94 | -0.73 | -0.76 |
| degrad_mIkb       | -1.77 | -2.06 | -1.50 | -1.80 |
| shuttle_RnaA20    | -0.96 | -1.68 | -0.52 | -0.57 |

6 of the seven estimates, all but `act_Ikb_by_Ikk` (-0.05), lie within
the intervals of the publication. Compared with the refit with all 20
candidates, the seven differences increase \\-2 \log L\\ by 28 with 13
fewer parameters, \\p = 0.01\\. All seven are among the 12 differences
retained by the scan. Compared with these, \\-2 \log L\\ increases by 8
with 5 fewer parameters, \\p = 0.14\\.

## Spike and slab

The spike-and-slab distribution [\[4\]](#ref-mitchell1988bayesian),
[\[5\]](#ref-george1993variable) of a difference is

\\p(\Delta_k) = (1 - \rho)\\ \delta(\Delta_k) + \rho\\
\mathcal{N}(\Delta_k;\\ 0, \tau^2),\\

with [inclusion
probability](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#def-inclusion-probability)
\\\rho\\ (`prob_compound`) and slab standard deviation \\\tau\\
(`tau_compound`, log scale).
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) estimates
the parameters, \\\rho\\ and \\\tau\\ from the marginal likelihood, a
sum over the
[subsets](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#def-subset)
of nonzero differences ([Methods \> Sparsity
priors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#approximate-marginal)),
and reports \\p_0 = \Pr(\Delta_k = 0 \mid y)\\ for every difference.

The same 20 candidates are used; if both partners of a product were
candidates, neither would attain a probability of one half.
[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md) performs
1000 fits from starts around the reduced fit, followed by 200 from
starts around the best fit:

``` r

# the changes as spike-and-slab random effects: 1000 starts of msem(), the population parameters
# drawn around the fit of the reduced model with sd 1 on the log scale, the probability of a change
# starting at 0.2 and the spread at 0.5
initSS <- c(initDCF, prob_compound = 0.2, tau_compound = 0.5)
set.seed(3)
fitDCF <- msem(objSS, randomSS, initSS, fixed = gaugeReduced,
               control = list(sparseFit = list(trustControl = list(tolControl = tolerances))),
               fits = 1000, sd = 1, cores = getOption("dMod2.cores"))
```

``` r

dcfSS <- stored("Results/dcf.rds", "Scripts/dcf.R", root = ".", envir = new.env())
plotValues(dcfSS, round == 2)
```

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-12-1.png)

``` r

dcfSS$argument[c("prob_compound", "tau_compound")]
#> prob_compound  tau_compound 
#>     0.4106395     1.0817230
```

1 of the 997 starts around the reduced fit and 88 of the 196 starts
around the best fit converge to within 0.1 of the best value. For \\\rho
= 0.41\\, a difference is expected in 8 of the 20 rate constants. For
\\\tau = 1.08\\, a difference typically corresponds to a factor of 2.9.
The figure shows the probability of a difference, \\1 - p_0\\, labeled
with the difference in the most probable subset; crosses mark the seven
differences of the publication:

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-14-1.png)

The most probable subset contains 6 differences, all among the seven of
the publication, with the same signs. The subset does not contain
`act_Ikb_by_Ikk` (\\p_0 = 0.91\\). A refit of this subset without the
slab increases \\-2 \log L\\ by 28 relative to all 20 candidates, a
refit of the seven differences of the publication by 28. Compared with
these seven, the subset increases \\-2 \log L\\ by 0.07 with 1 fewer
parameter, \\p = 0.80\\.

The figure compares the model at the spike-and-slab estimates with the
data (Fig. 2c). Observables measured at only one time point are omitted,
as is `ipNFkB_ibNFkB`, which is constant in the model:

![](guide-sparse-deviations_files/figure-html/unnamed-chunk-16-1.png)

## L1 scan and spike and slab

Both methods use the same data, model, prior and 20 candidates:

| method           | differences | -2 log L | p against all 20 |
|:-----------------|------------:|---------:|-----------------:|
| L1 scan and test |          12 |  -414.40 |            0.012 |
| spike and slab   |           6 |  -405.95 |            0.014 |
| publication      |           7 |  -406.01 |            0.009 |
| all candidates   |          20 |  -434.04 |            1.000 |

The spike-and-slab approach requires neither a scan over \\\lambda\\ nor
refits. The penalty shrinks the differences and shifts the optimum. At
the selected \\\lambda\\, 4 of the 12 retained differences have the
opposite sign of the refit without penalty, so the magnitudes are taken
from the refit. The median deviation of the spike-and-slab differences
from the refit of the same subset is 0.03. The most probable subset is
contained in the 12 differences retained by the scan and does not fit
the data significantly worse, \\p = 0.21\\ for the 6 excluded
differences.

The L1 scan tests only subsets that correspond to the penalized optimum
at some \\\lambda\\, whereas the spike-and-slab approach weights every
subset ([Methods \> Selection of
deviations](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#selection-of-deviations)).
The fit reports the most probable subset. The differences with \\p_0 \<
0.5\\, the median probability model, which is optimal for prediction
under broad conditions [\[6\]](#ref-barbieri2004optimal), are the same
here.

## Sparse random-effect distributions

`gr(group, dist = )` sets the random-effect distribution. Besides
[`normal()`](https://dmodverse.github.io/dMod2/reference/normal.md), two
distributions yield deviations of exactly zero unless the data require
them:

| distribution | a deviation \\\eta\\ of a group | hyperparameters |
|----|----|----|
| [`spikeSlab()`](https://dmodverse.github.io/dMod2/reference/normal.md) | `spike` with probability \\1 - \rho\\, otherwise \\\mathcal{N}(\mu_0, \tau^2)\\; `spike` and \\\mu_0\\ (`mean`) default to 0 | `prob_<grouping>`, `tau_<grouping>` |
| [`dirichletProcess()`](https://dmodverse.github.io/dMod2/reference/normal.md) | value of the cluster of the group: 0 for the population cluster, otherwise one \\\mathcal{N}(0, \tau^2)\\ draw per cluster | `concentration_<grouping>`, `tau_<grouping>` |

The symbols of a term share the hyperparameters (`_1`, `_2`, … for
several terms of one grouping), which are estimated unless specified, as
in `spikeSlab(tau = 0.5)`. Normal and sparse random effects of one
grouping can be combined. `em(method = "focei")` supports all of these
distributions, by the [Laplace
approximation](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#laplace-approximation)
and the sum over subsets or partitions, or the [EC
approximation](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#expectation-consistent-approximation)
where that sum has too many terms or the data couple the clusters to
other random effects; `method = "quadrature"` integrates spike-and-slab
models on a [sparse
grid](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#adaptive-sparse-grid-quadrature)
to a tolerance; `method = "saem"` samples. Settings: `control$sparseFit`
in [`?em`](https://dmodverse.github.io/dMod2/reference/em.md).

[Dirichlet-process](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#dirichlet-process-random-effects)
random effects determine which groups share the same value: groups and
population value form clusters, and the concentration controls the
propensity of a group to form a new cluster. `"focei"` sums exactly over
the partitions of up to 14 groups; `"saem"` samples partitions, also in
combination with normal and default
[`spikeSlab()`](https://dmodverse.github.io/dMod2/reference/normal.md)
random effects (`spike` and `mean` 0, no hyperprior). Where `"saem"`
computes \\-2 \log L\\ by importance sampling, `valueSE` is the standard
error.

## Reported structure

The fit reports the most probable subset (spike and slab) or partition
(Dirichlet process). `fit$random` contains one row per group and random
effect:

| column | content |
|----|----|
| `mode` | exactly the spike, or the posterior mean given the structure |
| `se` | posterior standard deviation over spike and slab |
| `p0` | posterior probability of the spike or the population cluster |
| `cluster` | 0 for the population value, 1, 2, … for deviating groups or clusters |
| `data` | whether the random effect affects data of the group; present only if some do not |

`fit$slab` lists the hyperparameters. A random effect without data of
the group remains at 0, with \\p_0 = 1 - \rho\\ for the spike and slab.

Standard errors: with spike-and-slab random effects,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) inverts the empirical
information of the group scores plus the terms of the priors and of the
conditions without random effects. If the number of groups is too small
for the number of parameters,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) results in an error and
the standard errors are `NA`. Standard errors are not available for
[`dirichletProcess()`](https://dmodverse.github.io/dMod2/reference/normal.md)
fits. `confint(method = "profile")` computes intervals for both
([Methods \> Standard
errors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#standard-errors)).

## Switching parameters off

With `spike = -Inf` on a parameter in an exponential,
`insert(trafo, "k <- exp(k)")`, the spike corresponds to a rate of 0:
the reaction is absent, and `p0` is the posterior probability of the
absence. `gr(dist = )` without a grouping combines all conditions in one
group. With `0 +`, the random effect is then the parameter itself and
the fit selects reactions. With a grouping,
`k ~ 1 + (1 | gr(ID, dist = spikeSlab(spike = -Inf)))` switches the
reaction off per group.

The example has two species with four candidate rates. In the simulated
data, `x` is produced and degraded, whereas `y` is only degraded:

``` r

rates <- c("a0", "a1", "b0", "b1")
xSw <- Xs(odemodel(eqnvec(x = "a0 - a1*x", y = "b0 - b1*y"), modelname = "switch_x", compile = FALSE))
gSw <- Y(eqnvec(x = "x", y = "y"), xSw, modelname = "switch_g", compile = FALSE)
trafoSw <- define(NULL, "p <- p", p = c("x", "y", rates)) |>
  branch(table = data.frame(row.names = "C1", one = 1)) |>
  insert("k <- exp(k)", k = rates) |>
  insert(k ~ 0 + (1 | gr(dist = spikeSlab(prob = 0.5, tau = 1, mean = log(0.5), spike = -Inf))), k = rates)
pSw <- P(trafoSw, modelname = "switch_p", compile = FALSE)
compile(gSw, xSw, pSw, output = "switch")
times <- seq(0, 10, by = 0.5)
set.seed(2)
noisy <- function(n, v) data.frame(name = n, time = times, value = v + rnorm(length(times), 0, 0.05),
                                   sigma = 0.05)
dataSw <- datalist(C1 = rbind(noisy("x", 2 - 1.5 * exp(-0.5 * times)), noisy("y", 2 * exp(-0.3 * times))))
objSw <- normL2(dataSw, gSw * xSw * pSw)
far <- c(x = 20, y = 20)
```

In the start `far`, the initial values are too high by factors of 40 and
10. A burn-in fits the [fixed
effects](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-fixed-effect)
for a random subset of present reactions before the sum over subsets:

``` r

set.seed(1)
fitSw <- em(objSw, randomEffects(pSw), init = far, verbose = FALSE,
            control = list(sparseFit = list(burnin = TRUE)))
fitSw$phases
#>   phase    approx iterations      value converged seconds failed
#> 1     1    burnin         11 2588.98159      TRUE   0.017      0
#> 2     2 meanfield          2  -95.12004      TRUE   0.092      0
#> 3     3        ec          1  -95.07580      TRUE   0.016      0
#> 4     4     exact          1  -95.12004      TRUE   0.081      0
fitSw$random[, c("eta", "mode", "p0")]
#>   eta        mode        p0
#> 1  a0  0.01735696 0.0000000
#> 2  a1 -0.68584252 0.0000000
#> 3  b0        -Inf 0.9999634
#> 4  b1 -1.18035445 0.0000000
```

The sum is computed in phases, each starting from the estimates of the
previous one: the approximations `"meanfield"` and `"ec"`, then
`"exact"`, the sum over all subsets, which is skipped for more than
`termBudget = 4096` subsets ([Methods \> Phases and
burn-in](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#phases-and-burn-in)).
`value` is \\-2 \log L\\ in the approximation of the phase, and for the
burn-in the data term plus prior at the mode. For models far from the
data, [`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md)
should be started with `sparseFit = list(burnin = TRUE)` in `control`,
which draws a subset per start. For starts around a fitted model, as for
DCF above, no burn-in is required.

## Hyperpriors

With one group, as in the selection of reactions, `prob` and `tau` are
determined by few candidates: an estimated `prob` ([empirical
Bayes](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#def-empirical-bayes))
tends to 0 or 1, and an estimated `tau` follows the modes. Both can be
fixed, as above, or assigned
[hyperpriors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#def-hyperprior):

``` r

spikeSlab(prob = betaPrior(1, 1), tau = halfCauchyPrior(1), mean = log(0.5), spike = -Inf)
```

With `betaPrior(1, 1)`, `prob` is integrated out and every number of
candidates in the slab is equally likely a priori. With a scale prior on
`tau`, the posterior mode is used. With many groups, estimation without
hyperpriors remains the default. Details: [Methods \>
Hyperpriors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#hyperpriors).

Reference:
[`randomEffects()`](https://dmodverse.github.io/dMod2/reference/randomEffects.md),
[`spikeSlab()`](https://dmodverse.github.io/dMod2/reference/normal.md),
[`dirichletProcess()`](https://dmodverse.github.io/dMod2/reference/normal.md),
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md),
[`msem()`](https://dmodverse.github.io/dMod2/reference/msem.md),
[`plotValues()`](https://dmodverse.github.io/dMod2/reference/plotValues.md),
[`plotTrace()`](https://dmodverse.github.io/dMod2/reference/plotTrace.md),
[`plotRandomEffects()`](https://dmodverse.github.io/dMod2/reference/plotRandomEffects.md),
[`plotPars()`](https://dmodverse.github.io/dMod2/reference/plotPars.md)

[← 7. Nonlinear mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md) \| [9.
Alignment of relative data measurements
→](https://dmodverse.github.io/dMod2/articles/guide-alignment.md)

## References

\[1\]

A. Oppelt *et al.*, “Model-based identification of TNFα-induced
IKKβ-mediated and IκBα-mediated regulation of NFκB signal transduction
as a tool to quantify the impact of drug-induced liver injury
compounds,” *npj Systems Biology and Applications*, vol. 4, no. 1, p.
23, 2018, doi:
[10.1038/s41540-018-0058-z](https://doi.org/10.1038/s41540-018-0058-z).

\[2\]

B. Steiert, J. Timmer, and C. Kreutz, “L1 regularization facilitates
detection of cell type-specific parameters in dynamical systems,”
*Bioinformatics*, vol. 32, no. 17, pp. i718–i726, 2016, doi:
[10.1093/bioinformatics/btw461](https://doi.org/10.1093/bioinformatics/btw461).

\[3\]

R. Tibshirani, “Regression shrinkage and selection via the lasso,”
*Journal of the Royal Statistical Society: Series B*, vol. 58, no. 1,
pp. 267–288, 1996, doi:
[10.1111/j.2517-6161.1996.tb02080.x](https://doi.org/10.1111/j.2517-6161.1996.tb02080.x).

\[4\]

T. J. Mitchell and J. J. Beauchamp, “Bayesian variable selection in
linear regression,” *Journal of the American Statistical Association*,
vol. 83, no. 404, pp. 1023–1032, 1988, doi:
[10.1080/01621459.1988.10478694](https://doi.org/10.1080/01621459.1988.10478694).

\[5\]

E. I. George and R. E. McCulloch, “Variable selection via Gibbs
sampling,” *Journal of the American Statistical Association*, vol. 88,
no. 423, pp. 881–889, 1993, doi:
[10.1080/01621459.1993.10476353](https://doi.org/10.1080/01621459.1993.10476353).

\[6\]

M. M. Barbieri and J. O. Berger, “Optimal predictive model selection,”
*The Annals of Statistics*, vol. 32, no. 3, pp. 870–897, 2004, doi:
[10.1214/009053604000000238](https://doi.org/10.1214/009053604000000238).
