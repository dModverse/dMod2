# JAK2-STAT5 signaling (Bachmann 2011)

How do the feedbacks of CIS, SOCS3 and SHP1 shape the response of JAK2-STAT5 signaling to
erythropoietin (Epo) in erythroid progenitor cells (CFU-E)? Bachmann et al. (2011) built a model
of the receptor, STAT5 and the two transcriptional feedbacks and fitted it to time courses,
perturbations and dose responses. The project rebuilds that model as a reaction network, fits it
by a multistart within the bounds of the publication and imports the same problem from PEtab.

## Model and data

| | |
|---|---|
| receptor | Epo receptor with JAK2, phosphorylated at two sites; SOCS3 inhibits every phosphorylation, CIS the second site, active SHP1 resets the receptor |
| STAT5 | phosphorylated by JAK2 and the receptor, shuttles into the nucleus |
| feedbacks | CIS and SOCS3 transcribed by nuclear pSTAT5, each transcript delayed by five nuclear stages; overexpression terms for the perturbation experiments |
| data | 541 measurements, 13 experiments in 36 conditions, 20 observables, on log10 (`data(bachmann)`) |
| parameters | 113: dynamic parameters, scales, offsets and standard deviations, within the bounds of the publication |

## Fit

200 fits from starts drawn uniformly within the bounds (`fit.R`, about 100 core hours). All
converged. The best value of the objective is −480.30, the value of the published optimum,
reached by 9 fits within 0.1; the plateaus above it are local optima. The fits come from an earlier
version of dMod2; the current one evaluates the saved best fit to the same value.

![Waterfall of the 200 fits](Plots/waterfall.png)

The dynamic parameters on the three best plateaus: most are determined to a narrow range, a few
(`CISInh`, `CISRNATurn`, `SOCS3Turn`) spread on the third.

![Parameters of the best plateaus](Plots/parameters.png)

## Best fit

Reference time course at 5 units/ml Epo; lines the model, bands one standard deviation of the
error model:

![Reference time course](Plots/reference.png)

Perturbations against their controls: transcription blocked by actinomycin D, CIS, SOCS3 and SHP1
overexpressed.

![Perturbations](Plots/perturbations.png)

Dose responses, each measured at one time:

![Dose responses](Plots/dose.png)

## Run

`main.R` runs the project: `Models/` defines the model, `Scripts/` computes, saves to `Results/`
and draws `Plots/`. Saved results are read, missing ones computed. Open `bachmannMSB2011.Rproj`
and run it, or step through the scripts from the project root:

| script | computes | saves |
|---|---|---|
| `Models/model.R` | data, reactions, observables, error model, conditions, objective; compiles into `wd/` | |
| `Scripts/fit.R` | multistart of 200 fits | `Results/fits.rds` |
| `Scripts/plots.R` | the figures of this page from `Results/` | `Plots/*.png` |
| `Scripts/petab.R` | the problem from the PEtab benchmark collection, compared with `model.R` at the published values, and `model.R` written as PEtab | `Results/petab/` |

## Reference

Bachmann J, Raue A, Schilling M, Böhm ME, Kreutz C, Kaschek D, Busch H, Gretz N, Lehmann WD,
Timmer J, Klingmüller U (2011). Division of labor by dual feedback regulators controls JAK2/STAT5
signaling over broad ligand range. *Molecular Systems Biology* 7, 516.
[doi:10.1038/msb.2011.50](https://doi.org/10.1038/msb.2011.50)
