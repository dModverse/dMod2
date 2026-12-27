# Theophylline, warfarin and mavoglurant

How reliably do FOCEI, adaptive quadrature and SAEM in `em()` find the optimum of a population
model, how many of their fits converge, and what does a fit cost? The project fits three
standard data sets from many starts and shows the diagnostics of the fit it reports
(`plotVPC()`, `plotResiduals()`, `plotRandomEffects()`, `plotCombined()`).

## Models

| data | subjects | model | random effects | error |
|---|---|---|---|---|
| `Theoph` | 12, one oral dose | one compartment, first-order absorption | Ka, V, Cl | additive |
| `warfarin` | 32, one oral dose | one compartment; prothrombin complex activity by turnover, synthesis inhibited by the concentration | V, Cl, baseline pca0, kout | combined for cp, additive for pca |
| `mavoglurant` | 120, infusion, 78 on two occasions | two compartments, clearances scaled by weight^0.75, volumes by weight | CL, V1, Q, V2, CL between occasions | combined |

Parameters and random effects are log-normal. -2 log L of FOCEI is the FOCE approximation; quadrature and SAEM report the
quadrature of the marginal likelihood, so their values differ from those of FOCEI by the
approximation. The SAEM fits are compared to FOCEI by -2 log L of FOCEI at the SAEM estimates.

## Theophylline

200 starts per method, perturbed with standard deviation 1 on the log scale
(`Scripts/theophyllineMultistart.R`, which the guide chapter on mixed effects also reads).

| method | flip-flop optimum | starts | upper plateau | starts | other optima | unconverged | seconds, 200 fits on 20 cores |
|---|---|---|---|---|---|---|---|
| FOCEI | 352.93 | 22 | 359.40 | 167 | 11 | 0 | 22 |
| quadrature | 354.49 | 22 | 360.73 | 167 | 11 | 0 | 54 |
| SAEM | 354.47 | 20 | 360.74 | 168 | 12 | 2 | 199 |

-2 log L per optimum, starts within 1 of it. All three methods find the same two optima; 11 or 12
starts per method end 54 to 80 higher, at local optima where the random effects of Ka and V have standard
deviations of 0.8 to 1.7 (0.63 and 0.14 on the upper plateau).

FOCEI has a separate objective, so the values do not compare with those of quadrature and SAEM:

<img src="Plots/theophyllineWaterfallFOCEI.png" alt="Theophylline waterfall, FOCEI" width="330"> <img src="Plots/theophyllineWaterfallQuadratureSAEM.png" alt="Theophylline waterfall, quadrature and SAEM" width="540">

With one oral dose, absorption and elimination can swap: in the lower optimum absorption is the slow
step (Ka 0.085 1/h), the volume shrinks to 1.7 L and the variance of Ka goes to 0. The likelihood
prefers it by 6.5, but theophylline spreads through the body water, about 0.5 L/kg; a prior on V
selects the upper plateau. The diagnostics are therefore those of the FOCEI fit from the initial
values, which stays on the upper plateau: Ka 1.59 1/h, V 31.8 L (0.46 L/kg at the mean weight of
70 kg), Cl 2.75 L/h.

![Theophylline VPC](Plots/theophyllineVPC.png)

## Warfarin

100 starts per method, perturbed with standard deviation 2 (`Scripts/warfarin.R`).

| method | best -2 log L | within 0.1 | failed | unconverged | median seconds per fit | total seconds |
|---|---|---|---|---|---|---|
| FOCEI | 2395.01 | 68 | 0 | 12 | 39 | 4236 |
| SAEM | 2395.32 | 60 | 0 | 30 | 930 | 131886 |

-2 log L of FOCEI at the best SAEM estimate: 2395.11.

FOCEI has a separate objective, so the values do not compare with those of SAEM. Fits more than
130 above the best lie on the upper edge of the figures, 13 of FOCEI and one of SAEM:

<img src="Plots/warfarinWaterfallFOCEI.png" alt="Warfarin waterfall, FOCEI" width="440"> <img src="Plots/warfarinWaterfallSAEM.png" alt="Warfarin waterfall, SAEM" width="440">

The steps are local optima:

| above the best | FOCEI | SAEM | what differs |
|---|---|---|---|
| 3 | 12 | 1 | the variance of kout is 0 |
| 23 to 24 | 3 | 1 | the variance of pca0 is 0 (one FOCEI fit: also that of kout) |
| 114 to 116 | 3 | 6 | flip-flop: absorption is the slow step, Ka 0.017 1/h and V 0.21 L |

The steps of SAEM at 17, 24, 32, 51 and 67 are not converged: there an error component runs to 0 or Ka to infinity,
and the fit uses up the 5000 iterations `control$saem$nEM` allows after the burn-in. Ten FOCEI
fits stop more than 780 above the best with a large gradient and are reported as not converged.

![Warfarin VPC](Plots/warfarinVPC.png)

## Mavoglurant

100 starts per method, perturbed with standard deviation 2 (`Scripts/mavoglurant.R`).

| method | best -2 log L | within 0.1 | failed | unconverged | median seconds per fit | total seconds |
|---|---|---|---|---|---|---|
| FOCEI | 21597.79 | 58 | 0 | 3 | 361 | 42660 |
| SAEM | 21570.46 | 11 | 0 | 39 | 3329 | 388993 |

-2 log L of FOCEI at the best SAEM estimate: 21598.10.

FOCEI has a separate objective, so the values do not compare with those of SAEM. Fits far
above the best lie on the upper edge of the figures, 4 of FOCEI (more than 1 above) and 18 of SAEM
(more than 5 above):

<img src="Plots/mavoglurantWaterfallFOCEI.png" alt="Mavoglurant waterfall, FOCEI" width="440"> <img src="Plots/mavoglurantWaterfallSAEM.png" alt="Mavoglurant waterfall, SAEM" width="440">

38 FOCEI fits end 0.44 higher, at a second optimum (see Convergence). The converged SAEM fits spread
over 0.05 to 0.47 above the best value. Most of this is the error of the quadrature that evaluates
them, not distinct optima: ten of these fits, spread over 0.42, evaluated on finer grids (`tol` 0.01
instead of 0.1) lie 0.4 to 0.8 lower, within 0.24 of each other and in another order.

![Mavoglurant VPC](Plots/mavoglurantVPC.png)

## Convergence

- **SAEM.** After the burn-in SAEM draws at fixed parameters and takes Newton steps on the mean score
  until the expected rise of -2 log L from the Monte Carlo error is below `mcTol` (0.05) and the
  Hessian is positive definite. A converged fit may therefore lie a few tenths above the optimum
  along a weakly determined direction, for warfarin the variance of kout and the absolute error of cp
  (relative standard error 210 %).
- **SAEM, theophylline.** The two unconverged fits reach the iteration limit at local optima 74 and 77 above
  the best value.
- **FOCEI, mavoglurant.** The 38 fits 0.44 higher are a second converged optimum with a smaller
  additive error (0.45 instead of 0.65 ng/mL). The inner mode search of one subject takes 240 to 470
  steps; `innerControl$iterlim` is 1000, so it reaches the modes from any warm start and -2 log L at
  fixed parameters does not depend on the evaluation before.
  Three of the four fits further up, 980 to 8900 above the best, are reported as not converged.
- **SAEM, mavoglurant.** The 39 unconverged fits reach the limit of 2000 iterations. 14 of them lie
  within 1 of the best value, seven are 1.4 to 4.3 higher, in five of these the additive error ran to 0,
  and 18 end 11 to 3950 higher. All fits further than 1 above the best value are unconverged.

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open `pharmacometrics.Rproj`
and run it, or step through the scripts from the project root:

| script | content |
|---|---|
| `Models/theophylline.R`, `Models/warfarin.R`, `Models/mavoglurant.R` | data, model and objective, loaded by the scripts |
| `Scripts/theophyllineMultistart.R` | multistarts of FOCEI, quadrature and SAEM, saves `Results/multistart.rds` |
| `Scripts/theophylline.R` | summary, the FOCEI fit on the upper plateau, plots |
| `Scripts/warfarin.R`, `Scripts/mavoglurant.R` | multistarts, best FOCEI fit, plots |

The multistarts are `msem()` fits. `Scripts/cache.R` saves them to `Results/` without the
compiled model and reads them from there when present; delete a file to fit again.
Compiled models are in `wd/`. On 20 cores the multistarts take 5 min (theophylline),
2.2 h (warfarin) and 8.7 h (mavoglurant).
`Plots/` also holds per model observed against predicted values, residuals, individual fits
and random effects.

## References

- `Theoph`: Boeckmann AJ, Sheiner LB, Beal SL (1994), NONMEM Users Guide, Part V; Pinheiro JC,
  Bates DM (2000), Mixed-Effects Models in S and S-PLUS, Springer. Data set of the R package
  datasets.
- `warfarin`: package nlmixr2data, after Funaki T, Holford N, Fujita S (2018), Population PKPD
  analysis using nlmixr2 and NONMEM, PAGJA 2018; O'Reilly RA, Aggeler PM, Leong LS (1963), Journal
  of Clinical Investigation 42(10):1542-1551; O'Reilly RA, Aggeler PM (1968), Circulation
  38:169-177.
- `mavoglurant`: package nlmixr2data; Wendling T, Tsamandouras N, Dumitras S, Pigeolet E,
  Ogungbenro K, Aarons L (2016), Reduction of a whole-body physiologically based pharmacokinetic
  model to stabilise the Bayesian analysis of clinical data, The AAPS Journal 18(1):196-209.
