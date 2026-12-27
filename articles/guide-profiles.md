# 5. Profile likelihood

The [profile
likelihood](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-profile-likelihood)
[\[1\]](#ref-raue2009structural) quantifies how well the data constrain
each parameter. This chapter computes the profiles of the full model at
the best fit of
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.md),
tests the core model of the publication and computes the profiles of a
[reduced
model](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-reduced-model).

## Profile likelihood and confidence intervals

The profile of a parameter is the
[objective](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-objective)
minimized over the other parameters as a function of the fixed one. The
95 % [confidence
interval](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-confidence-interval)
consists of the values for which the [data
term](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-data-term)
exceeds the minimum by at most 3.84, the 95 % quantile of \\\chi^2_1\\.
A profile open towards \\-\infty\\ indicates that the process can be
switched off, a profile open towards \\+\infty\\ that the process can be
instantaneous ([Methods \>
Shapes](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#shapes)).

| argument of [`profile()`](https://dmodverse.github.io/dMod2/reference/profile.md) | use |
|----|----|
| `method = "integrate"` (default) | follows the [constrained optimum](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-constrained-optimum) as a curve, each step corrected by a short fit |
| `method = "optimize"` | refits at every step |
| `stepControl = list(stop = "data")` | ends a profile at the threshold of the data term, not of the objective; `confint(val.column = "data")` reads the interval |
| `delta = profileThreshold()` | other thresholds |
| `limits`, `side` | range of the profiled parameter, one side only |
| `cores` | profiles in parallel ([Remote computing](https://dmodverse.github.io/dMod2/articles/guide-remote-computing.html#threads-and-processes)) |

## Profiles of the full model

`profiles.R` refits the best fit of the multistart as `refit` and
replaces the
[prior](https://dmodverse.github.io/dMod2/articles/methods-objective.html#prior)
by one of standard deviation 20 centered at this fit, so that the data
term determines the shape of the profiles. The model is then fitted once
more:

``` r

# the profiles replace the prior of model.R by one of standard deviation 20 at the refit, so that
# the data term shapes them; they start at the optimum of that objective, one fit from the refit
objProfile <- normL2(data, prd, e) + constraintL2(refit$argument, sigma = 20) + stability
fitProfile <- trust(objProfile, refit$argument, fixed = gauge, rinit = 0.1, rmax = 10,
                    iterlim = 1000, tolControl = tolerances)
best <- fitProfile$argument
```

Each side of a profile terminates when the data term has increased by
the
[threshold](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-threshold)
or the parameter has changed by 7:

``` r

# the profiles integrated, every step re-optimized, each side until the data term has risen by the
# threshold or the parameter has moved by 7 on the natural log scale, the settings of refit.R.
# helix.R runs one profile per array task.
limits <- c(lower = -7, upper = 7)
profiles <- profile(objProfile, best, names(best), fixed = gauge, limits = limits,
                    stepControl = list(stop = "data"), algoControl = list(reoptimize = TRUE),
                    optControl = list(iterlim = 100, tolControl = tolerances),
                    cores = getOption("dMod2.cores"))
```

The results are loaded from `Results/profiles.rds`. A profile value
clearly below the fit would indicate a better optimum. Here the
difference is within the noise of the fits:

``` r

saved <- readRDS("Results/profiles.rds")
profiles <- saved$profiles
c(fit = saved$fitProfile$value, lowest = min(profiles$value))
#>       fit    lowest 
#> -516.4301 -516.4321
```

``` r

intervals <- confint(profiles, level = 0.95, val.column = "data")
table(lower = is.finite(intervals$lower), upper = is.finite(intervals$upper))
#>        upper
#> lower   FALSE TRUE
#>   FALSE     2   13
#>   TRUE      5   43
```

Both bounds are finite for 43 of 63 parameters. The following figure
contains the open profiles except those of scales, offsets and bleaching
rates:

``` r

readable <- list(ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 3)),
                 ggplot2::theme(aspect.ratio = 1, strip.text = ggplot2::element_text(size = 8),
                                strip.clip = "off", legend.position = "bottom"),
                 ggplot2::labs(x = "log value", color = NULL, linetype = NULL))
```

``` r

open <- with(intervals, name[!is.finite(lower) | !is.finite(upper)])
plotProfile(profiles, mode %in% c("data", "prior"), name %in% open,
            !grepl("^(s|off|tau)_", name), ncol = 4) + readable
```

![](guide-profiles_files/figure-html/unnamed-chunk-7-1.png)

`act_Ikk_by_TNF` and the factors of nuclear import are bounded only from
below, the basal rates only from above. The profiles of `inh_Ikk` and
`eta_act_Nfk_Base_c_NfkpIkb` are flat: the data do not constrain these
parameters.

## Parameter paths

[`plotPaths()`](https://dmodverse.github.io/dMod2/reference/plotPaths.md)
displays the compensation by the other parameters along a profile
([parameter
path](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-parameter-path)).
The following parameters change by more than 3 along the profile of
`int_Nfk`:

``` r

path <- as.data.frame(profiles)[profiles$whichPar == "int_Nfk", names(saved$fitProfile$argument)]
moving <- names(which(sapply(path, function(v) diff(range(v))) > 3))
plotPaths(profiles, partner %in% setdiff(moving, "int_Nfk"), whichPar = "int_Nfk") +
  ggplot2::facet_wrap(~partner) + ggplot2::theme(aspect.ratio = 1) +
  ggplot2::labs(x = "change of int_Nfk", y = "change of the parameter")
```

![](guide-profiles_files/figure-html/unnamed-chunk-8-1.png)

`eta_int_Ikb` and `eta_int_pNfk` increase by the amount by which
`int_Nfk` decreases. The data determine the products, the import rates
of IκBα and pNFκB, and are compatible with a vanishing import of
unphosphorylated NFκB.

## Predictions along a profile

[`plotArray()`](https://dmodverse.github.io/dMod2/reference/plotArray.md)
computes predictions along one side of a profile, colored by the
profiled parameter; `fixed` adds the
[gauge](https://dmodverse.github.io/dMod2/articles/methods-symmetries.html#gauge-and-reduction).
Along the upper side of `degrad_RnaA20` the transcript `RnaA20`
decreases by more than a factor of ten, while the protein A20 remains
nearly unchanged:

``` r

plotArray("degrad_RnaA20", profiles, x * pSS * p, seq(0, 360, 2), condition == "TNF",
          name %in% c("RnaA20_2", "RnaA20", "A20"), direction = "up", nSim = 5, fixed = gauge) +
  ggplot2::facet_wrap(~name, scales = "free_y") + ggplot2::theme(aspect.ratio = 1) +
  ggplot2::labs(x = "time [min]", y = "concentration [a.u.]")
```

![](guide-profiles_files/figure-html/unnamed-chunk-9-1.png)

## Core model of the publication

The core model of the publication has 29 reactions
[\[2\]](#ref-oppelt2018model), Table S5 and fixed values (Tables S8 and
S9). The table compares these values on the log scale with the intervals
of the full model:

| setting | parameter | value | interval |
|:---|:---|:---|:---|
| no basal activation of IKK | `act_Ikk_Base` | \\-\infty\\ | (\\-\infty\\, -7.8) |
| no inhibition of IKK by A20 | `inh_Ikk` | \\\infty\\ | (\\-\infty\\, \\\infty\\) |
| basal phosphorylation of IκBα only in the complex with pNFκB | `act_Ikb_Base` | \\-\infty\\ | (\\-\infty\\, -5.2) |
| IκBα phosphorylated by pIKK at the same rate in the complexes with NFκB and pNFκB | `eta_act_Ikb_c_pNfkIkb` | 0.0 | (\\-\infty\\, 2.6) |
| NFκB phosphorylated by pIKK only | `act_Nfk_Base` | \\-\infty\\ | (\\-\infty\\, -5.7) |
| ppIKK phosphorylates neither IκBα nor NFκB | `eta_s_ppIkk` | \\-\infty\\ | (\\-\infty\\, -0.5) |
| NFκB and pNFκB released at the same rate | `eta_split_pNfkpIkb` | 0.0 | (-0.8, 1.5) |
| slow receptor deactivation, 0.001 per minute | `deact_TNFR` | -6.9 | (\\-\infty\\, -1.3) |
| slow import of NFκB, 0.01 per minute | `int_Nfk` | -4.6 | (\\-\infty\\, -2.7) |
| fast dephosphorylation of nuclear pNFκB, 1000 per minute | `deact_pnNfk` | 6.9 | (-1.3, 0.4) |
| fast formation of the nuclear complex, 1000 per minute | `eta_form_complex_nuc` | 5.0 | (0.2, 11.6) |
| fast export of the complex, 1000 per minute | `ext_nNfkIkb` | 6.9 | (0.2, 8.6) |
| no offset | `off_IkBa` | \\-\infty\\ | (\\-\infty\\, -3.2) |
| no offset | `off_ipIkBa_ibIkBa` | \\-\infty\\ | (\\-\infty\\, -1.6) |
| no bleaching | `tau_A20GFP` | \\-\infty\\ | (\\-\infty\\, -10.2) |

All values except one lie within the interval. The data constrain
`deact_pnNfk` to 0.27 to 1.5 per minute, below the fixed 1000. The core
model also contains one delay step of the A20 transcript instead of two,
a difference that is not tested by any profile.

The likelihood ratio test assesses all settings jointly. `variants.R`
fits the core model and variants that release one setting. The scale
`s_ipNFkB_ibNFkB`, whose profile is open below, is set to 0 in all of
them. The following variants reduce the data term by more than 1:

| released                              | lower by | above full | threshold |
|:--------------------------------------|---------:|-----------:|----------:|
| two delay steps of the A20 transcript |     4.74 |      22.45 |     27.59 |
| separate factor `eta_split_pNfkpIkb`  |     3.39 |      23.80 |     26.30 |
| `deact_pnNfk` estimated               |     1.21 |      25.98 |     26.30 |
| `off_ipIkBa_ibIkBa` estimated         |     3.01 |      24.18 |     26.30 |

The data term of the core model exceeds that of the full model by 27.2.
The threshold for 17 removed parameters is 27.59, and the core model is
accepted. The two delay steps and the separate factor together reduce
the data term by 8.14 with one additional parameter, which exceeds 3.84.

## Reduced model

`reduced.R` defines the core model with the two delay steps and the
separate factor. In the resting state all NFκB is bound in the complex
with IκBα and all IKK is inactive. This state is a [steady
state](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#def-steady-state)
for every parameter value, so neither
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md) nor a
[stability](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#stability)
term is required. The prior of the full model is applied to the
remaining parameters.

Code

``` r

# the core model of the publication (Table S5 of the supplement), with the two delay steps of the
# A20 transcript of the full model and a separate factor for the release of pNFκB
reactionsReduced <- eqnlist() |>
  assignCompartment(nIkb = "nucleus", pnNfk = "nucleus", nNfk = "nucleus", nNfkIkb = "nucleus",
                    volume = "Vnuc") |>
  addReaction("TNF", "TNF + TNFR", "uptake * TNF", "receptor activation") |>
  addReaction("TNFR", "", "deact_TNFR * TNFR", "receptor deactivation") |>
  # IKK activated by the receptors alone, without basal activation and inhibition by A20
  addReaction("Ikk", "pIkk", "act_Ikk_by_TNF * TNFR * Ikk", "IKK activation") |>
  addReaction("pIkk", "ppIkk", "act_pIkk * pIkk", "IKK phosphorylation") |>
  addReaction("ppIkk", "iIkk", "deact_ppIkk * ppIkk", "IKK inactivation") |>
  addReaction("iIkk", "Ikk", "trigger_iIkk * iIkk", "IKK recovery") |>
  # IκBα phosphorylated by pIKK in both complexes and basally only in the complex with pNFκB;
  # NFκB phosphorylated by pIKK only; ppIKK phosphorylates neither
  addReaction("NfkIkb", "NfkpIkb", "act_Ikb_by_Ikk * pIkk * NfkIkb", "IkBa phosphorylation by pIKK") |>
  addReaction("pNfkIkb", "pNfkpIkb", "act_Ikb_complex * pNfkIkb",
              "basal IkBa phosphorylation, pNFkB complex") |>
  addReaction("pNfkIkb", "pNfkpIkb", "act_Ikb_by_Ikk * pIkk * pNfkIkb",
              "IkBa phosphorylation by pIKK, pNFkB complex") |>
  addReaction("NfkIkb", "pNfkIkb", "act_Nfk_by_Ikk * pIkk * NfkIkb", "NFkB phosphorylation by pIKK") |>
  addReaction("NfkpIkb", "pNfkpIkb", "act_Nfk_by_Ikk * eta_act_Nfk_c_NfkpIkb * pIkk * NfkpIkb",
              "NFkB phosphorylation by pIKK, pIkBa complex") |>
  addReaction("NfkpIkb", "Nfk + pIkb", "split_NfkpIkb * NfkpIkb", "release of NFkB") |>
  addReaction("pNfkpIkb", "pNfk + pIkb", "split_NfkIkb * eta_split_pNfkpIkb * pNfkpIkb",
              "release of pNFkB") |>
  addReaction("Nfk + Ikb", "NfkIkb", "form_complex * Nfk * Ikb", "complex formation") |>
  addReaction("", "mIkb", "prod_mIkb_by_nNfk * nNfk", "IkBa transcription") |>
  addReaction("mIkb", "", "degrad_mIkb * mIkb", "IkBa transcript degradation") |>
  addReaction("", "Ikb", "prod_Ikb * mIkb", "IkBa translation") |>
  addReaction("pIkb", "", "degrad_Ikb * pIkb", "pIkBa degradation") |>
  addReaction("Ikb", "nIkb", "int_Nfk * eta_int_Ikb * Ikb", "IkBa import") |>
  addReaction("pNfk", "pnNfk", "int_Nfk * eta_int_pNfk * pNfk", "pNFkB import") |>
  addReaction("Nfk", "nNfk", "int_Nfk * Nfk", "NFkB import") |>
  addReaction("pnNfk", "nNfk", "deact_pnNfk * pnNfk", "nuclear pNFkB dephosphorylation") |>
  addReaction("nIkb + nNfk", "nNfkIkb", "form_complex_nuc * nNfk * nIkb",
              "nuclear complex formation") |>
  addReaction("nNfkIkb", "NfkIkb", "ext_nNfkIkb * nNfkIkb", "complex export") |>
  addReaction("", "RnaA20_1", "build_RnaA20 * nNfk", "A20 transcription") |>
  addReaction("RnaA20_1", "RnaA20_2", "shuttle_RnaA20 * RnaA20_1", "A20 transcript, delay 1") |>
  addReaction("RnaA20_2", "RnaA20", "shuttle_RnaA20 * RnaA20_2", "A20 transcript, delay 2") |>
  addReaction("RnaA20", "", "degrad_RnaA20 * RnaA20", "A20 transcript degradation") |>
  addReaction("", "A20", "build_A20 * RnaA20", "A20 translation") |>
  addReaction("A20", "", "degrad_A20 * A20", "A20 degradation")
```

``` r

# the readout whose scale goes to 0 is the offset
observablesReduced <- observables
observablesReduced["ipNFkB_ibNFkB"] <- "log(off_ipNFkB_ibNFkB)"
```

``` r

# at rest all NFκB is bound to IκBα and all IKK inactive, the other states are 0: without basal
# activation this is a steady state for every parameter value, as in the publication; TNFα added
# at time 0 as in model.R
modelReduced <- odemodel(reactionsReduced, events = events, modelname = "oppelt_red_ode", compile = FALSE)
xReduced <- Xs(modelReduced, options = list(atol = 1e-10, rtol = 1e-8))
gReduced <- Y(observablesReduced, xReduced, modelname = "oppelt_red_obs", compile = FALSE)
eReduced <- Y(errors, gReduced, modelname = "oppelt_red_err", compile = FALSE)
resting <- c(NfkIkb = "totalNfk", Ikk = "totalIkk")
resting <- c(resting, structure(rep("0", length(setdiff(reactionsReduced$states, names(resting)))),
                                names = setdiff(reactionsReduced$states, names(resting))))

# the fixed values of the publication (Tables S8 and S9): fast processes at 1000 per minute, slow
# receptor deactivation and NFκB import, offsets and bleaching that vanish
fixedReduced <- c(deact_TNFR = 1e-3, int_Nfk = 1e-2, deact_pnNfk = 1000, form_complex_nuc = 1000,
                  ext_nNfkIkb = 1000, off_IkBa = 0, off_ipIkBa_ibIkBa = 0, tau_A20GFP = 0)
trafoReduced <- eqnvec() |>
  define("x <- x", x = setdiff(getParameters(xReduced, gReduced, eReduced),
                               reactionsReduced$states)) |>
  define("x <- y", x = names(fixedReduced), y = fixedReduced) |>
  define("x <- y", x = names(resting), y = resting) |>
  insert("x <- exp(x)", x = .currentSymbols) |>
  define("TNF <- 0") |>
  branch(covariates(data)) |>
  define("dose_TNF <- 0", conditionMatch = "control") |>
  define("dose_TNF <- 1", conditionMatch = "TNF")
pReduced <- P(trafoReduced, modelname = "oppelt_red_par", compile = FALSE)
```

``` r

compile(gReduced, xReduced, pReduced, eReduced, output = "oppelt_red",
        cores = getOption("dMod2.cores"))
prdReduced <- gReduced * xReduced * pReduced
```

``` r

# the prior of model.R on the parameters that remain
outerReduced <- getParameters(prdReduced)
# the basal phosphorylation in the pNFκB complex at the product of the two rates it replaces
muReduced <- c(mu, act_Ikb_complex = mu[["act_Ikb_Base"]] + mu[["eta_act_Ikb_Base_c_pNfkIkb"]])[outerReduced]
sigmaReduced <- c(sigma, act_Ikb_complex = sqrt(sigma[["act_Ikb_Base"]]^2 +
                                                  sigma[["eta_act_Ikb_Base_c_pNfkIkb"]]^2))[outerReduced]
gaugeReduced <- gauge[intersect(names(gauge), outerReduced)]
objReduced <- normL2(data, prdReduced, eReduced) + constraintL2(muReduced, sigma = sigmaReduced)
```

`refit.R` fits the reduced model starting from the estimates of the full
model and from 50 starts around that fit, and compares the data terms.
The results are loaded from `Results/reduced.rds`:

``` r

# the data terms of the two models, the difference against the 95% quantile of chi-square with
# the number of parameters the reduction removed
dataFull <- normL2(data, prd, e)(full$argument, fixed = gauge)$value
dataReduced <- normL2(data, prdReduced, eReduced)(bestReduced, fixed = gaugeReduced)$value
removed <- length(full$argument) - length(bestReduced)
ratio <- c(full = dataFull, reduced = dataReduced, difference = dataReduced - dataFull,
           removed = removed, threshold = qchisq(0.95, removed))
```

``` r

reduced <- readRDS("Results/reduced.rds")
reduced$ratio
#>       full    reduced difference    removed  threshold 
#> -511.16897 -492.11682   19.05215   16.00000   26.29623
```

The difference is below the threshold, so the reduced model is not
rejected by the data.

## Profiles of the reduced model

``` r

intervalsReduced <- confint(reduced$profiles, level = 0.95, val.column = "data")
table(lower = is.finite(intervalsReduced$lower), upper = is.finite(intervalsReduced$upper))
#>       upper
#> lower  FALSE TRUE
#>   TRUE     1   46
```

With the prior and settings of the full model, all parameters are
[identifiable](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-identifiable)
except `form_complex`. The profile of this parameter is bounded below at
0.016 on the log10 scale and open above, with a plateau 3.8 above the
optimum; the publication reports (-0.21, 3.03). Three profiles exhibit a
second minimum within the interval:

``` r

special <- c("form_complex", "degrad_A20", "degrad_RnaA20", "shuttle_RnaA20")
plotProfile(reduced$profiles, mode == "data", name %in% special, ncol = 4) + readable
```

![](guide-profiles_files/figure-html/unnamed-chunk-17-1.png)

The exchange of `degrad_A20` and `degrad_RnaA20` leaves every readout
and the prior invariant and is thus a [discrete
symmetry](https://dmodverse.github.io/symident/method/global.html)
([Symmetries \> Discrete
symmetries](https://dmodverse.github.io/dMod2/articles/guide-symmetries.html#discrete-symmetries)).
The profile of `degrad_RnaA20` passes through the mirror image of the
optimum, within 0.0005 of the data term at the optimum. The second
minimum of `shuttle_RnaA20`, 1.62 above the optimum, is a distinct local
optimum with nearly equal degradation rates (-2.8 and -2.79). The
estimates of the publication, \\-4.72\\ and \\-4.46\\
[\[2\]](#ref-oppelt2018model), Table S7, are also similar.

## Profiles in the fundamental domain

The [fundamental
domain](https://dmodverse.github.io/symident/method/global.html)
`degrad_A20 < degrad_RnaA20` contains the optimum and eliminates the
exchange symmetry. `fundamental.R` uses the
[reparametrization](https://dmodverse.github.io/dMod2/articles/methods-symmetries.html#def-reparametrization)
that `symmetryReduction(branch = "degrad_A20 < degrad_RnaA20")` returns.
It is implemented by one additional line in the parameter transformation
before `insert("x <- exp(x)")`:

``` r

define("degrad_RnaA20 <- degrad_A20 + delta_RnaA20")
```

`delta_RnaA20` is assigned the prior of `degrad_RnaA20`; equal rates
correspond to `delta_RnaA20` \\\to -\infty\\. The fit and the profiles,
computed with the settings of the reduced model, are loaded from
`Results/fundamental.rds`:

``` r

fundamental <- readRDS("Results/fundamental.rds")
c(reduced = reduced$fitProfile$value, fundamental = fundamental$fitProfile$value)
#>     reduced fundamental 
#>   -492.4257   -492.4257
```

The figure contains the profiles of the parameters affected by the
exchange:

``` r

plotProfile(fundamental$profiles, mode == "data",
            name %in% c("degrad_A20", "delta_RnaA20", "shuttle_RnaA20"), ncol = 3) + readable
```

![](guide-profiles_files/figure-html/unnamed-chunk-23-1.png)

No profile extends into the mirror image. The profile of `delta_RnaA20`
is open below and approaches a plateau 1.62 above the optimum at equal
rates. The upper bound of `degrad_A20` decreases from -0.94 to -2.37;
the interval bounds of the parameters not affected by the exchange
change by at most 0.0006.

Reference:
[`profile()`](https://dmodverse.github.io/dMod2/reference/profile.md),
[`profileThreshold()`](https://dmodverse.github.io/dMod2/reference/profileThreshold.md),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`plotProfile()`](https://dmodverse.github.io/dMod2/reference/plotProfile.md),
[`plotPaths()`](https://dmodverse.github.io/dMod2/reference/plotPaths.md),
[`plotArray()`](https://dmodverse.github.io/dMod2/reference/plotArray.md)

[← 4.
Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.md)
\| [6. Prediction uncertainty
→](https://dmodverse.github.io/dMod2/articles/guide-prediction-uncertainty.md)

## References

\[1\]

A. Raue *et al.*, “Structural and practical identifiability analysis of
partially observed dynamical models by exploiting the profile
likelihood,” *Bioinformatics*, vol. 25, no. 15, pp. 1923–1929, 2009,
doi:
[10.1093/bioinformatics/btp358](https://doi.org/10.1093/bioinformatics/btp358).

\[2\]

A. Oppelt *et al.*, “Model-based identification of TNFα-induced
IKKβ-mediated and IκBα-mediated regulation of NFκB signal transduction
as a tool to quantify the impact of drug-induced liver injury
compounds,” *npj Systems Biology and Applications*, vol. 4, no. 1, p.
23, 2018, doi:
[10.1038/s41540-018-0058-z](https://doi.org/10.1038/s41540-018-0058-z).
