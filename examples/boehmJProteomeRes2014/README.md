# STAT5 dimerization (Boehm 2014)

After erythropoietin (Epo) stimulation, STAT5A and STAT5B are phosphorylated and form three
dimers, which shuttle into the nucleus and back. Which rates do the relative phosphorylation
data of Boehm et al. (2014) determine, and how large are the measurement errors? The project
fits the model of the publication with an estimated error model, corrects the error estimate by
restricted maximum likelihood (REML), computes profile likelihoods and checks the hand-built
model against the PEtab form of the problem shipped with dMod2.

## Model

8 states in cytoplasm (volume 1.4) and nucleus (volume 0.45), 6 dynamic parameters:

| reaction | rate |
|---|---|
| 2 STAT5A → pApA, STAT5A + STAT5B → pApB, 2 STAT5B → pBpB | `k_phos*Epo(t)*` educts |
| pApA → nucpApA, pBpB → nucpBpB | `k_imp_homo*` dimer |
| pApB → nucpApB | `k_imp_hetero*pApB` |
| nucpApA → 2 STAT5A, nucpBpB → 2 STAT5B | `k_exp_homo*` dimer |
| nucpApB → STAT5A + STAT5B | `k_exp_hetero*nucpApB` |

The stimulus decays as `Epo(t) = 1.25e-7*exp(-Epo_degradation_BaF3*t)`. Three relative signals
are observed (pSTAT5A_rel, pSTAT5B_rel, rSTAT5A_rel), each with an estimated standard
deviation. All 9 parameters are estimated on log10; a weak prior (sigma 4) keeps the dynamic
ones finite.

## Data

`data(boehm)`: 16 time points between 0 and 240 min per observable, 48 points.

## Results

**Multistart.** 50 fits from random starts. 15 reach the best value (objective 279.6607), the
others end in local optima at least 14 above it. 5 of the 15 count as not converged: two
stagnate short of the optimum (3e-5 and 4e-4 above the best value), three stop on the trust
radius within 1e-6 of the best value. With the solver tolerances of the
publication (rtol 1e-6) the objective has an integration error of about 1e-4, above the
convergence tolerances of `trust()` (1e-6), and only 4 of 16 fits at the optimum converged;
`model.R` therefore integrates at atol 1e-10, rtol 1e-8.

![Waterfall of the multistart](Plots/waterfall.png)

**Error model.** Maximum likelihood underestimates the standard deviations, since the fitted
mean shrinks the residuals. `reml()` corrects them for the 6 degrees of freedom the mean uses
(effective rank 6, about 14 residual degrees of freedom per observable):

| standard deviation [%] | pSTAT5A_rel | pSTAT5B_rel | rSTAT5A_rel |
|---|---|---|---|
| ML | 3.87 | 6.61 | 3.15 |
| REML | 4.22 | 6.99 | 3.35 |

![Fit with one REML standard deviation](Plots/fit.png)

**Profiles.** 95% intervals (log10) from the data term, with the threshold of the F
distribution for 48 points and rank 6:

| parameter | value | lower | upper |
|---|---|---|---|
| Epo_degradation_BaF3 | -1.568 | -1.740 | -1.390 |
| k_exp_hetero | -4.411 | -Inf | -2.952 |
| k_exp_homo | -2.202 | -2.558 | -1.889 |
| k_imp_hetero | -1.788 | -1.911 | -1.658 |
| k_imp_homo | 1.470 | 0.099 | Inf |
| k_phos | 4.198 | 4.106 | 4.297 |

Two rates are practically non-identifiable: homodimer import is faster than phosphorylation
(open towards fast `k_imp_homo`), and the heterodimer barely returns within 240 min (open
towards slow `k_exp_hetero`). There only the prior rises.

![Profile likelihoods](Plots/profiles.png)

**PEtab.** At the published optimum the hand-built model and the PEtab import give the same
sum of squares, 47.97655.

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open
`boehmJProteomeRes2014.Rproj` and run it, or step through the scripts from the project root:

| script | does | writes |
|---|---|---|
| `Models/model.R` | reactions, observables, error model, parametrization, data, objective | |
| `Scripts/fit.R` | multistart and REML | `Results/fits.rds` |
| `Scripts/profiles.R` | profiles and confidence intervals | `Results/profiles.rds` |
| `Scripts/petab.R` | the PEtab import against the hand-built model | |
| `Scripts/plots.R` | the figures above | `Plots/*.png` |

Each script after `model.R` sources it when needed; generated sources and shared objects go to
`wd/`. Fits and profiles take about two minutes on four cores.

## References

- Boehm ME, Adlung L, Schilling M, Roth S, Klingmüller U, Lehmann WD (2014). Identification of
  isoform-specific dynamics in phosphorylation-dependent STAT5 dimerization by quantitative mass
  spectrometry and mathematical modeling. J Proteome Res 13:5685-5694.
  [doi:10.1021/pr5006923](https://doi.org/10.1021/pr5006923)
- Patterson HD, Thompson R (1971). Recovery of inter-block information when block sizes are
  unequal. Biometrika 58:545-554.
- Raue A, Kreutz C, Maiwald T, Bachmann J, Schilling M, Klingmüller U, Timmer J (2009).
  Structural and practical identifiability analysis of partially observed dynamical models by
  exploiting the profile likelihood. Bioinformatics 25:1923-1929.
  [doi:10.1093/bioinformatics/btp358](https://doi.org/10.1093/bioinformatics/btp358)
