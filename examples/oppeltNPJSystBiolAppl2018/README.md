# NFκB signaling (Oppelt 2018)

How does TNFα activate NFκB in HepG2 cells, and which steps does the hepatotoxic drug diclofenac
(DCF) change? The project fits the full model of Oppelt et al. (2018) to the data of the
publication, removes the symmetries, reduces the model by the profile likelihood to the core model
of the publication and selects the steps DCF changes. The
[guide](https://dmodverse.github.io/dMod2/articles/guide-model.html) of dMod2 goes through the
scripts chapter by chapter.

## Model and data

| | |
|---|---|
| reactions | 38, in cytoplasm and nucleus: TNF receptor, IKK activation, IκBα and A20 feedback, NFκB shuttling |
| start | the resting state of the untreated cells, solved by `Pimpl()` |
| parameters | 63 fitted, with a prior; a gauge of 8 coordinates removes the 8 Lie scalings |
| data | 312 measurements of untreated and TNFα-stimulated cells (Western blots, immunoprecipitations, imaging), 182 further ones under DCF |
| error model | standard deviations of the blots from the data set; a constant one on the log scale per imaging readout, fitted with the model |

Data of the publication in `Data/oppelt2018.csv`; model after the dMod implementation of
Daniel Kaschek.

## Fit

200 fits from starts drawn from the prior (`fit.R`). The best value of the objective is −488.68,
reached by 10 fits within 0.1. 187 fits converged; of the 13 others, 10 stopped by stagnation and 2
at the iteration limit, all at least 40 above the best value, and at 3 starts the model could not
be evaluated.

![Waterfall of the 200 fits](Plots/waterfall.png)

The best fit (lines, with one standard deviation of the error model as a band) and the data:

![Best fit against the data](Plots/prediction.png)

## Reduction

The profiles of all parameters (`profiles.R`) point to limits: rates that run to 0 or infinity
without changing the fit. Taking them leads to the core model of the publication (Table S5) with
two delay steps of the A20 transcript, a separate factor for the release of pNFκB and the NFκB
blot after NFκB precipitation reading the offset alone (`reduced.R`, `refit.R`).

| | data term | parameters removed | 95% threshold |
|---|---|---|---|
| full model | −511.17 | | |
| reduced model | −492.12 | 16 | |
| difference | 19.05 | | 26.30 |

The reduced model is not rejected; 46 of the 47 parameters have a finite 95% profile interval.

## Prediction

The 95% prediction band of nuclear IκBα after TNFα, not measured, in the reduced model
(`prediction.R`):

![Prediction band of nuclear IκBα](Plots/band.png)

## DCF

Every rate constant of the reduced model may change under DCF; an L1 penalty on the changes
selects which (`dcf.R`, as Fig. 2a of the publication). In color the 12 changes kept at the
selected strength (dashed line):

![L1 paths of the DCF changes](Plots/dcfpaths.png)

`dcf.R` also selects the changes by spike-and-slab random effects.

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open
`oppeltNPJSystBiolAppl2018.Rproj` and run it, or step through the scripts from the project root:

| script | computes | saves |
|---|---|---|
| `Models/model.R` | data, the full model, the resting state, objective, gauge; compiles into `wd/` | |
| `Scripts/symmetries.R` | Lie symmetries of the full model (Python package symident) | `symmetries.rds`, `reduction.rds` |
| `Scripts/fit.R` | multistart of 200 fits | `fits.rds` |
| `Scripts/onefit.R`, `Scripts/sensitivities.R`, `Scripts/optimizers.R` | one fit, derivatives and the Hessian sources of `trust()` for the guide | `onefit.rds`, `sensitivities.rds`, `optimizers.rds` |
| `Scripts/profiles.R` | profiles of all parameters | `profiles.rds` |
| `Scripts/variants.R` | core model of the publication and variants, likelihood ratios | `variants.rds` |
| `Models/reduced.R`, `Scripts/refit.R` | the reduced model, fit and profiles | `reduced.rds` |
| `Scripts/discrete.R`, `Scripts/fundamental.R` | discrete symmetry of the reduced model, fit in the fundamental domain | `discrete.rds`, `fundamental.rds` |
| `Scripts/prediction.R` | prediction band | `prediction.rds` |
| `Scripts/dcf.R` | the changes by DCF | `dcf.rds`, `dcfL1.rds` |
| `Scripts/petab.R` | the model as a PEtab problem | `petab/` |
| `Scripts/plots.R` | the figures of this page from `Results/` | `Plots/*.png` |
| `Scripts/helix.R` | the expensive runs as SLURM array jobs on the Helix cluster | |

Every result in `Results/` holds the md5 of the files it was computed from in the attribute
`"stamp"`; the guide warns when one of them changed since.

## Reference

Oppelt A, Kaschek D, Huppelschoten S, et al. (2018). Model-based identification of TNFα-induced
IKKβ-mediated and IκBα-mediated regulation of NFκB signal transduction as a tool to quantify the
impact of drug-induced liver injury compounds. *npj Systems Biology and Applications* 4, 23.
[doi:10.1038/s41540-018-0058-z](https://doi.org/10.1038/s41540-018-0058-z)
