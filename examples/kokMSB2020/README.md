# IFN-α sensitization (Kok 2020)

A low first dose of IFN-α makes Huh7.5 hepatoma cells respond more strongly to a second dose a
day later, a high first dose makes them respond less. Kok et al. (2020) explain both by the
USP18, SOCS1 and SOCS3 feedbacks in one ODE model. The project rebuilds the core model of the
publication, checks structural identifiability, compares forward and reverse gradients, and
evaluates a multistart of 200 fits around the published optimum.

## Model

![Model scheme, Kok et al. (2020), Figure 2, CC BY 4.0](Plots/KokMSB2020_pathway.png)

41 states, 75 reactions:

| module | what the model holds |
|---|---|
| receptor | synthesis, IFN binding inhibited by SOCS1, USP18 and SOCS3, degradation of the active receptor promoted by SOCS1 and USP18 |
| signaling | STAT1/STAT2 heterodimers, STAT1 homodimers and ISGF3 (with IRF9), phosphorylated by the active receptor, shuttling into the nucleus |
| transcription | ISRE and GAS sites occupied by ISGF3, heterodimers and homodimers; mRNAs of STAT1, STAT2, IRF9, IRF2, USP18, SOCS1, SOCS3 |
| feedback | newly made proteins pass a linear chain of 1 to 5 states before they act, a delay without a delay differential equation |

IFN is given as events at 0 h and 24 h. Every condition starts at the unstimulated steady state,
solved in closed form in the parametrization. 85 parameters are estimated on the natural log,
with a wide prior (sigma 12).

## Data

`data(kok)`: immunoblots (log), qPCR (log fold change) and molecules per cell, 1918 points in
25 conditions and 22 observables. A condition `<experiment>_<ifn1>_<ifn2>` names the cell line
(WT, USP18 knock-down, USP18 overexpression) and the doses in U/ml at 0 h and 24 h.

## Results

**Structural identifiability.** `symmetryDetection()` finds 4 scaling symmetries over all 25
conditions (rank 92 of 96, proven, 16 s): the ISRE and GAS occupancy, SOCS1 and SOCS3 are seen
only through the rates they enter. The parametrization holds one parameter of each generator
fixed, as the publication does.

**Gradient.** At the published optimum one evaluation of the objective takes 0.06 s, with the
forward sensitivities of 85 parameters 5.2 s on one core (1.4 s on four), with the reverse sweep
0.20 s. At tighter tolerances, forward and reverse gradient agree to about 1%.

**Multistart.** 200 fits from starts drawn around the published optimum (sd 4 on the log scale)
ran on the bwForCluster Helix, 10 array tasks of 20 fits, about one hour per fit on one core.
The best fit reaches 4713.066, the published optimum 4713.841 under the same objective.
Evaluated with the current dMod2, all stored values reproduce to within 0.007.

![Waterfall of the 200 fits](Plots/waterfall.png)

The two best fits lie 0.01 apart, 28 fits lie within 1 of the best, 42 within 2; the
objective values rise from 4713 over a median of 4833 to 37240. The fits ran with
loose tolerances (`ftol = mtol = 1e-5`, `gtol = 1e-2`) and stopped on a small change in value
(46), a small predicted decrease (92) or stagnation (62). With the current `trust()`, which also
asks the full Gauss-Newton step to predict a decrease below `mtol`, none of them would count as
converged: that step still predicts a decrease of 0.01 to 0.4 (median 0.1) at every fit
within 100 of the best.

![Decrease predicted by the Gauss-Newton step at the stored fits](Plots/convergence.png)

Four stored fits from different heights (ranks 1, 10, 30, 60), continued with the current
`trust()` and the default tolerances, gain 0.007, 0.03, 0.10 and 0.06 in 33 to 64 iterations
(3 to 7 min each) and stay at their heights; three end converged, one on the trust radius. The
fits had stopped short of their optimum by about the decrease the Newton step predicts, but the
spread of the waterfall comes from many local optima, not from stops far from an optimum.
Finding the best one reliably takes many starts.

**Fit at the published optimum.** Lines are the model, points the data with one standard
deviation; the panels follow Figures 3, 5 and 7 of the publication.

![Single dose, immunoblots](Plots/singleDoseBlots.png)

![Single dose, qPCR](Plots/singleDoseMRNA.png)

![Second dose of 5000 U/ml at 24 h after prestimulation](Plots/secondDose.png)

![USP18 knock-down and overexpression](Plots/usp18.png)

**Sensitization.** The response is the area under the occupied ISRE sites in the 4 h after
5000 U/ml at 24 h, relative to the response without prestimulation. Prestimulation with up to
about 200 U/ml sensitizes the cell, most at about 10 U/ml (ratio 1.6); higher doses
desensitize it.

![Sensitization against the prestimulation dose](Plots/sensitization.png)

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open `kokMSB2020.Rproj` and run
it, or step through the scripts from the project root:

| script | does | writes |
|---|---|---|
| `Models/model.R` | data, model, parametrization, objective, published optimum | |
| `Scripts/symmetries.R` | structural identifiability with symident | |
| `Scripts/gradient.R` | cost of the objective, forward against reverse gradient | |
| `Scripts/fit.R` | the multistart on Helix through `distributedComputing()` | `Results/fits.rds` |
| `Scripts/check.R` | the stored fits evaluated with the current model | `Results/check.rds` |
| `Scripts/restart.R` | four stored fits continued with the current `trust()` | `Results/restart.rds` |
| `Scripts/plots.R` | the figures above | `Plots/*.png` |

Each script after `model.R` sources it when needed; generated sources and shared objects go to
`wd/`. `fit.R` needs an account on Helix (see the script); `Results/fits.rds` holds the fits
of that run, so the other scripts run without it. `symmetries.R` installs symident from PyPI on
first use.

## References

- Kok F, Rosenblatt M, Teusel M, et al. (2020). Disentangling molecular mechanisms regulating
  sensitization of interferon alpha signal transduction. Mol Syst Biol 16:e8955.
  [doi:10.15252/msb.20198955](https://doi.org/10.15252/msb.20198955)

The fits ran on the bwForCluster Helix; the authors acknowledge support by the state of
Baden-Württemberg through bwHPC and the German Research Foundation (DFG) through grant
INST 35/1597-1 FUGG.
