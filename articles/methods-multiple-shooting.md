# Multiple shooting

Single shooting integrates from the initial state over the whole time
axis. For oscillating or spiking systems the objective is rugged, with
many local minima and narrow valleys, because a parameter change shifts
all subsequent periods. In multiple shooting, short segments of the
trajectory are fitted and joined in the course of the optimization, so
more starts converge to the optimum.

## Usage

Multiple shooting is enabled by a control of the objective, which is
minimized by
[`trust()`](https://dmodverse.github.io/dMod2/articles/methods-trust.md):

``` r

obj <- normL2(data, g * x * p, multipleShootingControl = TRUE)
fit <- trust(obj, start)
fit$multipleShooting$violation                     # size of the remaining gaps
controls(obj, "multipleShootingControl") <- NULL   # single shooting again
```

The chain must have the form `g * x * p` with one
[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md) built on
`odemodel(..., includeTimeZero = FALSE)`. Exact Hessians, structured
secant updates and Hessian phases are not available with multiple
shooting; the complete list is given in
[`?trust`](https://dmodverse.github.io/dMod2/reference/trust.md).

## Segments and gaps

Multiple shooting [\[1\]](#ref-bock1983recent),
[\[2\]](#ref-baake1992fitting) cuts the time axis at nodes \\\tau_1 \<
\dots \< \tau_M\\ into segments and integrates segment \\j\\ from node
values \\s_j\\, the first from the initial state of the parameter
transformation. The node values are estimated together with the
parameters. The gap \\c_j\\ is the difference between the end state of
segment \\j\\ and the node value of the next segment, and the continuity
constraint requires every gap to be zero:

\\c_j = x(\tau\_{j+1};\\ \tau_j, s_j, \theta) - s\_{j+1} = 0 . \tag{1}\\

The node values of observed states are initialized at the data, so every
segment remains close to the data it covers for any parameters. At
convergence the trajectory is continuous and the result is a stationary
point of the single-shooting objective. With open gaps the node values
compensate for deviations that the parameters do not explain, so the
data term is not a measure of the goodness of fit.

## Condensed step

Bock’s generalized Gauss-Newton method, Gauss-Newton for least squares
with equality constraints, linearizes the residuals and the constraints
(1). With the end-state sensitivities \\G_j = \partial x_j / \partial
s_j\\ and \\P_j = \partial x_j / \partial \theta\\,

\\\Delta s\_{j+1} = \alpha\\ c_j + G_j\\ \Delta s_j + P_j\\ \Delta
\theta , \tag{2}\\

and the recursion yields \\\Delta s = \alpha z + S\\ \Delta\theta\\.
Substitution into the linearized residuals results in a Gauss-Newton
model in \\\Delta\theta\\ alone, with the dimension of single shooting.
This elimination of the node steps is condensing. \\\alpha = 1\\ closes
the linearized gaps, \\\alpha \< 1\\ closes a fraction of them where the
trust region does not allow the full step.

The trust region jointly bounds the steps of parameters and nodes,

\\\lVert D^{-1} \Delta\theta \rVert^2 + \lVert V (\alpha z + S\\
\Delta\theta) \rVert^2 \le r^2 , \tag{3}\\

with \\D\\ the scaling of the [bound
constraints](https://dmodverse.github.io/dMod2/articles/methods-trust.html#bound-constraints),
the identity without bounds, and \\V\\ the reciprocal scale of each
state: the data range for observed states, the simulation range
otherwise.

The acceptance of a step depends on both the objective function
\\\ell(\theta)\\ and the scaled gap size \\h = \lVert V c \rVert\\, the
Euclidean norm of the gaps in units of the state scale.
`stepControl$acceptance` selects the rule:

| `acceptance` | accepts a trial point if |
|----|----|
| `"filter"` (default) | it lowers \\h\\ or \\\ell\\ by a margin against the current point and every pair \\(h, \ell)\\ stored from earlier iterates, the filter of Fletcher and Leyffer [\[3\]](#ref-fletcher2002nonlinear) |
| `"merit"` | it lowers the exact penalty \\\ell + \mu h\\ |
| `"natural"` | the simplified step at the trial point, current Jacobians with trial residuals and gaps, has shrunk: Bock’s natural level function [\[4\]](#ref-peifer2007parameter); Gauss-Newton Hessian and fixed \\\sigma\\ only |

A rejected step whose gaps did not close as predicted is repeated once
with the gaps of the trial point, the second-order correction.
`converged = TRUE` requires \\h\\ below `tolControl$ctol`.

## Continuity annealing

For a start far from the optimum, the condensed step can be forced
through a regime that does not occur in the data, such as a spike
threshold. With `stepControl$anneal` (enabled by default), the function

\\\ell + w \lVert V c \rVert^2 \tag{4}\\

is therefore first minimized over parameters and nodes, where \\w\\
starts at one and increases tenfold per stage. The optimization then
proceeds with the exact method. This procedure is precision annealing
[\[5\]](#ref-ye2015improved) with a fixed schedule and requires forward
sensitivities.

## Node placement

`nodes = "auto"` (default) starts from ten segments per condition, or
one per half oscillation of the data if this number is larger, and
bisects a segment during the fit where

- the spectral radius of \\G_j\\, the expansion of the linearized flow,
  exceeds `growth`,
- the RMS of the weighted residuals exceeds `misfit` and twice the
  condition median, or
- the solve fails.

`nodes = "transitions"` places a fixed node immediately before every
fast change in the data, such as a spike or the jump of a relaxation
oscillator, so that an incorrect timing results in a gap. Numeric node
times fix the layout.

The node values of observed states are initialized at the data. The
remaining node values are obtained from a simulation in which the
observed states are reset to the data at each data time, replacement
synchronization [\[6\]](#ref-pecora1990synchronization): driven states
such as a voltage-gated variable become independent of their initial
value and follow the measured trajectory.

## Options for difficult fits

| option | effect |
|----|----|
| `init = "spline"`, `"simulation"` | node values from a smoothing spline [\[7\]](#ref-horbelt2002parameter) or from the simulation at the start parameters |
| `charts = c(phi = "angle")`, `"log10"` | gap of an angle modulo \\2\pi\\; node values of a positive state on the log scale |
| `breaks` | nodes without continuity constraint [\[8\]](#ref-voss2004nonlinear) |
| `stepControl$twoPhase` | first fits the parameters with the nodes held at the start [\[7\]](#ref-horbelt2002parameter); for noisy node values, as on spiking traces |
| `stepControl$regularize` | fixes condensed directions with a small singular value [\[4\]](#ref-peifer2007parameter) |
| `stepControl$restore` | filter restoration: steps that only reduce the gaps where the filter accepts no step |

The first three are entries of `multipleShootingControl`, described in
[`?normL2`](https://dmodverse.github.io/dMod2/reference/normL2.md). The
step controls are disabled by default, since each is beneficial for some
problems and detrimental for others.

## FitzHugh-Nagumo oscillator

The FitzHugh-Nagumo oscillator [\[9\]](#ref-fitzhugh1961impulses),

\\\dot V = c\\(V - V^3/3 + R), \qquad \dot R = -(V - a + b R)/c ,
\tag{5}\\

is fitted to the voltage \\V\\ alone, 81 points on \\\[0, 20\]\\ with
noise of 0.1.

``` r

fhnDir <- file.path(tempdir(), "fitzhughNagumo")
dir.create(fhnDir, showWarnings = FALSE)
fhn <- eqnvec(V = "c*(V - V^3/3 + R)", R = "-(V - a + b*R)/c")
fhnModel <- odemodel(fhn, modelname = "fhn_ode", includeTimeZero = FALSE, compile = FALSE,
                     outdir = fhnDir)
fx <- Xs(fhnModel, options = list(atol = 1e-10, rtol = 1e-10))
fg <- Y(c(y = "V"), f = fx, modelname = "fhn_obs", compile = FALSE, outdir = fhnDir)
fp <- P(eqnvec(V = "V", R = "R", a = "a", b = "b", c = "exp(lc)"), condition = "C",
        modelname = "fhn_p", compile = FALSE, outdir = fhnDir)
compile(fx, fg, fp, output = "fhn", cores = 6)
fhnPrd <- fg * fx * fp

fhnTruth <- c(V = -1, R = 1, a = 0.2, b = 0.2, lc = log(3))
tt <- seq(0, 20, by = 0.25)
set.seed(1)
yy <- fhnPrd(tt, fhnTruth, deriv = FALSE)[[1]][, "y"]
fhnData <- as.datalist(data.frame(name = "y", time = tt, value = yy + rnorm(length(tt), 0, 0.1),
                                  sigma = 0.1, condition = "C"))
fhnSS <- normL2(fhnData, fhnPrd)
fhnMS <- normL2(fhnData, fhnPrd, multipleShootingControl = TRUE)
```

Forty starts are generated by perturbing the initial states with a
standard deviation of 1.5 and \\a\\, \\b\\, \\\log c\\ with a standard
deviation of 1.

``` r

set.seed(7)
fhnStarts <- parframe(do.call(rbind, lapply(1:40, function(i)
  fhnTruth + c(rnorm(2, 0, 1.5), rnorm(3, 0, 1)))))
fhnFit <- function(obj, ...)
  as.parframe(mstrust(obj, center = fhnStarts, cores = 4, iterlim = 300, ...))
fhnRuns <- list("single shooting" = fhnFit(fhnSS),
                "multiple shooting, filter" = fhnFit(fhnMS),
                "multiple shooting, merit" = fhnFit(fhnMS, stepControl = list(acceptance = "merit")))
```

A hit is a fit with a single-shooting objective within 0.1 of the best
value. The objective is re-evaluated by single shooting because the data
term can lie below the optimum when gaps are open.

``` r

fhnRuns <- readRDS("results/fitzhughNagumo.rds")
fhnValue <- function(f) apply(as.matrix(f[, names(fhnTruth)]), 1, function(th)
  fhnSS(th, deriv = FALSE)$value)
fhnBest <- min(unlist(lapply(fhnRuns, fhnValue)))
do.call(rbind, lapply(names(fhnRuns), function(method) {
  f <- fhnRuns[[method]]
  hits <- sum(fhnValue(f) <= fhnBest + 0.1)
  data.frame(method, converged = sum(f$converged), hits, medianEval = stats::median(f$neval),
             evalPerHit = if (hits > 0) round(sum(f$neval) / hits) else NA_real_)
}))
#>                      method converged hits medianEval evalPerHit
#> 1           single shooting        19   17        301        424
#> 2 multiple shooting, filter        37   37         38         74
#> 3  multiple shooting, merit        36   36         38         88
```

Multiple shooting converges to the optimum from more than twice as many
starts and requires a sixth of the evaluations per hit. The results of
filter and merit function differ only slightly. An evaluation covers the
time axis once, as in single shooting, plus the node-value
sensitivities.

Reference:
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md),
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md),
[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md),
[`controls()`](https://dmodverse.github.io/dMod2/reference/controls.md)

## References

\[1\]

H. G. Bock, “Recent advances in parameter identification techniques for
O.D.E.” in *Numerical treatment of inverse problems in differential and
integral equations*, vol. 2, P. Deuflhard and E. Hairer, Eds., in
Progress in scientific computing, vol. 2., Boston: Birkhäuser, 1983, pp.
95–121. doi:
[10.1007/978-1-4684-7324-7_7](https://doi.org/10.1007/978-1-4684-7324-7_7).

\[2\]

E. Baake, M. Baake, H. G. Bock, and K. M. Briggs, “Fitting ordinary
differential equations to chaotic data,” *Physical Review A*, vol. 45,
no. 8, pp. 5524–5529, 1992, doi:
[10.1103/PhysRevA.45.5524](https://doi.org/10.1103/PhysRevA.45.5524).

\[3\]

R. Fletcher and S. Leyffer, “Nonlinear programming without a penalty
function,” *Mathematical Programming*, vol. 91, no. 2, pp. 239–269,
2002, doi:
[10.1007/s101070100244](https://doi.org/10.1007/s101070100244).

\[4\]

M. Peifer and J. Timmer, “Parameter estimation in ordinary differential
equations for biochemical processes using the method of multiple
shooting,” *IET Systems Biology*, vol. 1, no. 2, pp. 78–88, 2007, doi:
[10.1049/iet-syb:20060067](https://doi.org/10.1049/iet-syb:20060067).

\[5\]

J. Ye, N. Kadakia, P. J. Rozdeba, H. D. I. Abarbanel, and J. C. Quinn,
“Improved variational methods in statistical data assimilation,”
*Nonlinear Processes in Geophysics*, vol. 22, no. 2, pp. 205–213, 2015,
doi: [10.5194/npg-22-205-2015](https://doi.org/10.5194/npg-22-205-2015).

\[6\]

L. M. Pecora and T. L. Carroll, “Synchronization in chaotic systems,”
*Physical Review Letters*, vol. 64, no. 8, pp. 821–824, 1990, doi:
[10.1103/PhysRevLett.64.821](https://doi.org/10.1103/PhysRevLett.64.821).

\[7\]

W. Horbelt, J. Timmer, and H. U. Voss, “Parameter estimation in
nonlinear delayed feedback systems from noisy data,” *Physics Letters
A*, vol. 299, no. 5–6, pp. 513–521, 2002, doi:
[10.1016/S0375-9601(02)00748-X](https://doi.org/10.1016/S0375-9601(02)00748-X).

\[8\]

H. U. Voss, J. Timmer, and J. Kurths, “Nonlinear dynamical system
identification from uncertain and indirect measurements,” *International
Journal of Bifurcation and Chaos*, vol. 14, no. 6, pp. 1905–1933, 2004,
doi:
[10.1142/S0218127404010345](https://doi.org/10.1142/S0218127404010345).

\[9\]

R. FitzHugh, “Impulses and physiological states in theoretical models of
nerve membrane,” *Biophysical Journal*, vol. 1, no. 6, pp. 445–466,
1961, doi:
[10.1016/S0006-3495(61)86902-6](https://doi.org/10.1016/S0006-3495(61)86902-6).
