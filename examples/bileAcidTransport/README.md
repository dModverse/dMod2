# Bile acid transport

How fast do hepatocytes take up bile acid, export it into the buffer and into the canaliculi,
and how fast does it flow back from the canaliculi when the tight junctions are opened? The
project fits a four-reaction model to two conditions, finds a structural non-identifiability in
the profiles, removes it, and ends with a prediction band from prediction profiles. The
multistarts run as background tasks through `distributedComputing()`.

## Model

| reaction | rate |
|---|---|
| TCA_buffer → TCA_cell (uptake) | `k_import*TCA_buffer` |
| TCA_cell → TCA_buffer (sinusoidal export) | `k_export_sinus*TCA_cell` |
| TCA_cell → TCA_cana (canalicular export) | `k_export_cana*TCA_cell` |
| TCA_cana → TCA_buffer (reflux) | `k_reflux*TCA_cana` |

Observed are `s*TCA_buffer` and `s*(TCA_cell + TCA_cana)`: the cells are measured together with
the canaliculi. With open junctions the reflux has a separate rate, `k_reflux_open`. All
parameters are estimated on log10.

## Data

`data(badata)`: bile acid in buffer and cells at 8 time points between 0.1 and 41, with closed
and with open junctions, 32 points.

## Results

**Free start.** 50 fits from random starts. Half of them end in the best optimum (objective
256.06), the others in two worse ones (305.13 and 492.3). One fit at the best value stops on the
trust radius and counts as not converged.

![Waterfalls of the two multistarts](Plots/waterfall.png)

The profiles of the scale `S` and of the initial amounts `TCA_CELL` and `TCA_CANA` are flat in
the data; only the prior bounds them. Along the profile of `S` the two initial amounts move
against it with slope -1: the scale and the initial amounts are one direction.

![Profiles of the free start](Plots/profilesFree.png)

![Paths along the profile of S](Plots/pathsS.png)

**Steady-state start.** The canaliculi start in balance with the cells,
`TCA_cana = TCA_cell*k_export_cana/k_reflux`, and the scale is fixed to 1. All 50 fits reach one
optimum (objective 255.29). `K_REFLUX_OPEN` stays open towards instantaneous reflux, so the last
step fixes it to `10^6`. The fit from the best steady-state fit reaches 255.25 and converges.

![Profiles of the steady-state start and with fixed reflux](Plots/profilesSteadyState.png)

95% confidence intervals with fixed reflux (log10):

| parameter | value | lower | upper |
|---|---|---|---|
| K_EXPORT_CANA | -1.257 | -1.847 | -0.668 |
| K_EXPORT_SINUS | -0.763 | -Inf | -0.618 |
| K_IMPORT | -0.717 | -0.813 | -0.635 |
| K_REFLUX | -0.915 | -1.463 | -0.341 |
| TCA_CELL | 2.569 | 2.546 | 2.591 |

`K_EXPORT_SINUS` is open towards slow export: below about -2 the data cannot tell sinusoidal
export from none.

![Fit with fixed reflux](Plots/fit.png)

**Prediction band.** The cellular bile acid at time t becomes a parameter, tied to the model by
one extra data point; the profile of that parameter gives the confidence interval of the
prediction (Kreutz et al. 2012). At t = 20 the prediction is 298.2, the 95% interval
[287.8, 309.6].

![95% prediction band, closed junctions](Plots/band.png)

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open `bileAcidTransport.Rproj`
and run it, or step through the scripts from the project root:

| script | does | writes |
|---|---|---|
| `Models/model.R` | data, model, the three parametrizations and objectives | |
| `Scripts/fit.R` | multistarts as tasks through `distributedComputing()`, fit with fixed reflux | `Results/fits.rds` |
| `Scripts/profiles.R` | profiles of the three parametrizations, confidence intervals | `Results/profiles.rds` |
| `Scripts/prediction.R` | prediction profiles and the band | `Results/prediction.rds` |
| `Scripts/plots.R` | the figures above | `Plots/*.png` |

Each script after `model.R` sources it when needed. Generated sources and shared objects go to
`wd/`, job folders of `distributedComputing()` to `ba_fits_folder/` and `ba_fits_ss_folder/`
while the tasks run. All steps together take about three minutes on four cores.

## References

- Raue A, Kreutz C, Maiwald T, Bachmann J, Schilling M, Klingmüller U, Timmer J (2009).
  Structural and practical identifiability analysis of partially observed dynamical models by
  exploiting the profile likelihood. Bioinformatics 25:1923-1929.
  [doi:10.1093/bioinformatics/btp358](https://doi.org/10.1093/bioinformatics/btp358)
- Kreutz C, Raue A, Timmer J (2012). Likelihood based observability analysis and confidence
  intervals for predictions of dynamic models. BMC Systems Biology 6:120.
  [doi:10.1186/1752-0509-6-120](https://doi.org/10.1186/1752-0509-6-120)
