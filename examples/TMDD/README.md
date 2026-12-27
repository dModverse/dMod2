# Target-mediated drug disposition

Can a population fit recover the parameters of target-mediated drug disposition (TMDD) when only
the free drug is measured, part of it below the limit of quantification? The project simulates a
dose-ranging study of an antibody against a membrane-bound target, checks structural
identifiability, and fits the full TMDD model by FOCEI and by adaptive quadrature, each from 100
starts.

## Model

Free drug C binds the target R; the complex RC dissociates or is internalized; the target is
synthesized and degraded. Before the dose the target rests at R0 = ksyn / kdeg
(`steadyStates()`), and the free drug is integrated in log10 coordinates (`log10Transform()`).

| reaction | rate |
|---|---|
| C -> | CL C / V |
| C -> Cp, Cp -> C | Q C / V, Q Cp / Vp |
| C + R -> RC | kon C R |
| RC -> C + R | koff RC |
| RC -> | kint RC |
| -> R | ksyn = kdeg R0 |
| R -> | kdeg R |

Nine parameters (CL, V, Q, Vp, kon, koff, kint, kdeg, R0), log-normal random effects on CL, V and
R0 (20% CV), a constant error of 15% on the log scale.

## Data

The true parameters are the nominal ones of an antibody and a membrane-bound target in Gibiansky
and Gibiansky (2010). Five intravenous dose groups (10 to 1000 nmol) of 9 subjects, 8 samples from
one hour to eight weeks, free drug censored below 0.1 nmol/L. The seed gives the median share of
censored readings over seeds 1 to 50: seed 10, 80 of 360 readings (22%) below the limit.

![Simulated free drug](Plots/data.png)

## Identifiability

`symmetryDetection()` finds no Lie symmetry with the dose known and the target at rest before the
dose: structurally locally identifiable, rank 9 of 9, no discrete symmetry. Structurally the free
drug determines all nine parameters.

## Fits

Each method from the same 100 starts: the true values and 99 draws around them, N(0, 2) per
parameter on the log scale, one core per fit (`fit.R`, `msem()`, dMod2 0.18.3). A hit lies within
0.1 of the best -2 log L of the method.

| method | best -2 log L | hits | failed | unconverged | median seconds |
|---|---|---|---|---|---|
| FOCEI | -40.7168 | 55 | 0 | 13 | 302 |
| quadrature | -40.5574 | 66 | 0 | 3 | 764 |

FOCEI has a separate objective, so the values do not compare with those of the quadrature. Fits
more than 10 above the best lie on the upper edge of the figures: 21 of FOCEI and 17 of the quadrature,
39 or more above it, most of them with the variance of a random effect at 0:

<img src="Plots/waterfallFOCEI.png" alt="TMDD waterfall, FOCEI" width="440"> <img src="Plots/waterfallQuadrature.png" alt="TMDD waterfall, the quadrature" width="440">

The steps are local optima that differ in the target parameters:

| above the best | FOCEI | quadrature | what differs |
|---|---|---|---|
| 1.2 to 1.4 | 1 | 1 | the complex is not internalized, kint runs to 0 |
| 2.4 | 11 | 12 | fast dissociation, koff 84 per day, and more target, R0 0.50 nmol/L |
| 4.2 | 11 | 0 | fast internalization, kint above 7 per day, as in the truth |

The 11 starts that FOCEI leaves at 4.2 end 0.1 above the best with the quadrature, on the flat
direction of kon, kdeg and R0 described below.

Quadrature, up to level 5, ends where a step no longer lowers -2 log L on the rebuilt nodes (stop
"resolution"), at the best fit with a level error of 0.66 in -2 log L summed over the groups and
all 45 groups at the level cap. The importance sampling check at the quadrature estimate flags none
of the 45 groups. At the quadrature estimates FOCEI gives -40.583, 0.13 above the FOCEI optimum.

## Estimates

| parameter | unit | truth | FOCEI | SE (log) | quadrature | FOCEI at -38.34 | FOCEI at -36.50 |
|---|---|---|---|---|---|---|---|
| CL | L/day | 0.3 | 0.302 | 0.058 | 0.298 | 0.290 | 0.295 |
| V | L | 3 | 3.00 | 0.033 | 3.00 | 2.92 | 3.01 |
| Q | L/day | 0.2 | 0.180 | 0.058 | 0.179 | 0.190 | 0.187 |
| Vp | L | 3 | 2.81 | 0.058 | 2.80 | 2.89 | 2.78 |
| kon | L/(nmol day) | 5 | 9.80 | 2.30 | 9.58 | 33.4 | 7.11 |
| koff | 1/day | 0.25 | 0.051 | 0.72 | 0.048 | 84.2 | 0.112 |
| kint | 1/day | 15 | 0.299 | 0.43 | 0.302 | 2.85 | 7.35 |
| kdeg | 1/day | 15 | 18.6 | 2.31 | 18.8 | 2.69 | 19.1 |
| R0 | nmol/L | 0.1 | 0.065 | 2.31 | 0.065 | 0.502 | 0.070 |
| sigma | log scale | 0.149 | 0.148 | 0.054 | 0.147 | 0.149 | 0.149 |
| omega CL | log scale | 0.198 | 0.176 | 0.20 | 0.174 | 0.176 | 0.177 |
| omega V | log scale | 0.198 | 0.192 | 0.13 | 0.192 | 0.188 | 0.192 |
| omega R0 | log scale | 0.198 | 0.197 | 0.16 | 0.196 | 0.202 | 0.197 |

The linear disposition, the error model and the random effects come out close to the truth. The
target is weakly determined: kon, kdeg and R0 have standard errors of 2.3 on the log scale, a 95%
interval of a factor of about 90 either way, along one flat direction in which the three move
together. The best fit has slow internalization; the optimum with fast internalization, as
in the truth, is 4.2 worse in -2 log L. Structural identifiability holds, but
these data, free drug alone with a fifth of it censored, do not resolve the target, as Gibiansky
and Gibiansky (2010) found for a membrane-bound target from pharmacokinetic data.

The figure adds the local optimum at -38.34:

![Estimates against the truth](Plots/estimates.png)

## Diagnostics

The FOCEI fit for the subjects of the two lowest doses, where the readings fall below the limit
after one to three weeks (points at the limit):

![Data and predictions, doses 10 and 30](Plots/predictions.png)

CWRES, without the censored readings, and NPDE, with the censored readings imputed from 500
simulations, show no trend; the NPDE tests give p = 0.39 (mean), 0.83 (variance) and 0.57
(normality).

![CWRES and NPDE](Plots/residuals.png)

The prediction-corrected VPC per dose group, with the fraction of censored readings below:

![Visual predictive check](Plots/vpc.png)

Conditional draws of the random effects against their fitted distribution; shrinkage is 30% for
CL, 9% for V and 17% for R0.

![Random effects](Plots/randomEffects.png)

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open `TMDD.Rproj` and run it,
or step through the scripts from the project root:

| script | computes | saves |
|---|---|---|
| `Models/model.R` | the reactions, the simulated data, the objective; compiles into `wd/` | |
| `Scripts/identifiability.R` | Lie symmetries, needs the Python package symident >= 0.19.0 | |
| `Scripts/fit.R` | FOCEI and quadrature from 100 starts each by `msem()` | `focei.rds`, `quadrature.rds` |
| `Scripts/plots.R` | the figures of this page from `Results/` | `Plots/*.png` |

`Scripts/cache.R` saves the fits without the compiled model and restores the model on
reading. `fit.R` runs up to 20 fits at once and takes about 6 h on 20 cores; a saved result is read instead of computed, delete it to
fit again.

## Reference

Gibiansky L, Gibiansky E (2010). Target-mediated drug disposition model for drugs that bind to more
than one target. *Journal of Pharmacokinetics and Pharmacodynamics* 37, 323-346.
[doi:10.1007/s10928-010-9163-3](https://doi.org/10.1007/s10928-010-9163-3)
