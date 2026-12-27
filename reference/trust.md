# Non-Linear Optimization by a Trust-Region Method

`trust` minimizes (or maximizes) a smooth objective function for which
value, gradient and Hessian are available. It solves a Moré-Sorensen
trust-region subproblem exactly, via the full eigendecomposition of the
Hessian.

## Usage

``` r
trust(
  objfun,
  parinit,
  rinit = 0.1,
  rmax = 10,
  iterlim = 1000L,
  hessianMethod = c("gn", "bfgs", "sr1", "exact", "sbfgs", "ssr1", "gnsbfgs", "gnssr1"),
  phases = NULL,
  switches = NULL,
  parupper = NULL,
  parlower = NULL,
  boundary = c("reflective", "clip"),
  tolControl = NULL,
  qnControl = NULL,
  stepControl = NULL,
  minimize = TRUE,
  blather = FALSE,
  printIter = FALSE,
  traceFile = NULL,
  sparse = "auto",
  ...
)

trustL1(
  objfun,
  parinit,
  mu = 0 * parinit,
  one.sided = FALSE,
  lambda = 1,
  rinit = 0.1,
  rmax = 10,
  iterlim = 1000L,
  parupper = NULL,
  parlower = NULL,
  boundary = c("reflective", "clip"),
  tolControl = NULL,
  stepControl = NULL,
  minimize = TRUE,
  blather = FALSE,
  printIter = FALSE,
  traceFile = NULL,
  gate = NULL,
  fuse = NULL,
  ...
)
```

## Arguments

- objfun:

  Function whose first argument is a numeric vector of parameters,
  returning a list with components `value`, `gradient` and `hessian`. It
  is called with the logical arguments `deriv` and `hessian`, and with
  `deriv2 = TRUE` when an exact Hessian is requested, so it must accept
  them or `...`. `trustL1` calls it with the parameters and `...` only.

- parinit:

  Named numeric starting vector. Must be finite. Values outside
  `[parlower, parupper]` are clipped with a warning; with
  `boundary = "reflective"` they are moved just inside the box.

- rinit:

  Initial trust-region radius. Default `0.1`.

- rmax:

  Maximum trust-region radius. Default `10`.

- iterlim:

  Maximum number of trust-region iterations over all phases. Default
  `1000`.

- hessianMethod:

  Source of the model Hessian of a run without `phases`: `"gn"` the
  Gauss-Newton Hessian of the objective, `"bfgs"` or `"sr1"` a
  quasi-Newton update initialized according to `qnControl$hessianInit`,
  `"exact"` the exact Hessian at every iterate, which requires an
  objective with argument `deriv2`. The structured methods compute the
  Gauss-Newton Hessian at every iterate and add a correction estimated
  from the steps, initially zero: `"sbfgs"` by a BFGS update, `"ssr1"`
  by an SR1 update, which may be indefinite; `"gnsbfgs"` and `"gnssr1"`
  switch at every accepted step between the Gauss-Newton Hessian alone
  and the structured BFGS or SR1 model. They are treated as quasi-Newton
  phases for the stops and `qnEval`. The correction is computed from the
  secant of Dennis, Martínez and Tapia on the data rows that an
  objective of class `objfn` returns with `hessian = "structured"`, see
  [`objlist()`](https://dmodverse.github.io/dMod2/reference/objlist.md);
  without them from the gradient and the Gauss-Newton Hessian. The
  formulas are given in the methods article. All but `"gn"` require
  `boundary = "reflective"`. Also selects the control defaults below.
  With `phases`, each phase names a method, and this argument is an
  error. If missing, the hybrid of section Default method is used.

- phases:

  List of phases, each a list of settings, run sequentially and repeated
  from the first after the last. The handover to the next phase occurs
  at a value, model, step or stagnation stop, when a phase reaches the
  `iterlim` of that phase and when the radius has been constant for
  `radiusStall` iterations. A handover restarts the trust region at
  `rinit`, unless `keepRadius`, and discards the quasi-Newton pairs.
  Default `NULL`: one phase from `hessianMethod` and `qnControl`,
  evaluated with the `sweep` in `...`, or the phases of section Default
  method. Names of the list label the phases in the result, by default
  the Hessian source. Not available with multiple shooting and
  `boundary = "clip"`.

  `hessianMethod`

  :   Hessian source of the phase, as `hessianMethod`. Required.

  `iterlim`

  :   Maximum number of iterations of one run of the phase. Default
      `NULL`: only the total `iterlim`.

  `radiusStall`

  :   Number of consecutive iterations that leave the trust radius
      unchanged after which the handover occurs, the switch of the
      hybrid method of Fides (Fröhlich and Sorger 2022), which uses 20
      for a Gauss-Newton phase followed by BFGS. The count is reset at
      every change of the radius and at a handover; it has no effect if
      no handover remains. Default `NULL`: no such handover.

  `sweep`

  :   `"forward"` or `"reverse"`, the `sweep` the objective is evaluated
      with in the phase; a `sweep` in `...` is an error with `phases`.
      Default `NULL`: for `"bfgs"` and `"sr1"` reverse if the objective
      can be evaluated backwards at `parinit`, as with
      `derivMode = c("forward", "reverse")` throughout the chain,
      forward otherwise. A Gauss-Newton Hessian is always computed
      forward, also in the structured methods. A handover between phases
      of different sweep re-evaluates the current iterate. The result
      reports the sweeps as `phaseSweep`.

  `keepRadius`

  :   `TRUE` starts the phase at the trust radius of the handover
      instead of `rinit`. Default `FALSE`.

  `onStop`

  :   Effect of a value, model, step or stagnation stop in the phase:
      `"handover"` (default) initiates the next phase while `switches`
      remain, `"end"` ends the run. With `"end"` a handover occurs at
      `iterlim` and `radiusStall` only.

  `qnControl`

  :   Quasi-Newton settings of the phase, merged over `qnControl`; see
      there. `hessianInit` defaults to `"gn"` in every phase but the
      first: a quasi-Newton phase starts from the Gauss-Newton Hessian
      at the iterate of the handover. `"tracked"`, for a `"bfgs"` phase
      after the first with `qnMemory = 0`, starts it instead from a BFGS
      matrix maintained over the whole run: the Hessian at `parinit` of
      the first phase, made positive definite like a BFGS seed and
      updated with the accepted steps of the preceding phases, under the
      `qnCautious` test of the phase, and of the phase itself. Not
      available on the sparse path.

- switches:

  Number of handovers allowed. Default `NULL`: one fewer than the number
  of phases, so each runs once. A higher value repeats the cycle of
  phases, `0` runs the first phase only. The result reports the count as
  `nSwitch`.

- parupper, parlower:

  Upper and lower bounds. Unnamed: the first element applies to all
  parameters. Named: entries are matched by name, missing parameters are
  unbounded. Default `NULL`, unbounded.

- boundary:

  Box-bound handling, `"reflective"` (default) or `"clip"`. See section
  Box bounds.

- tolControl:

  List of convergence thresholds, merged into the defaults.

  `ftol`

  :   Change in objective value. Default `1e-6`.

  `mtol`

  :   Predicted model decrease, of the step taken and, at a convergence
      stop, of the full Newton step (section Convergence). `0` disables
      both the model test and the condition on the full Newton step.
      Default `1e-6`.

  `gtol`

  :   First-order optimality measure. Default `1e-6`.

  `xtol`

  :   Step norm. Default `0`, disabled.

  `rmin`

  :   Lower limit on the trust radius; falling below it stops the run
      with `converged = FALSE`. Default `0`, disabled.

  `ctol`

  :   Multiple shooting only: scaled gap size below which the trajectory
      is considered continuous; no other test stops the run before.
      Default `1e-6`.

  `trustL1` uses `ftol`, `mtol`, `gtol`, `xtol` and `rmin`.

- qnControl:

  List of quasi-Newton settings, merged into the defaults and used in a
  quasi-Newton or structured phase; `hessianInit` also in a first phase
  of source `"gn"`. A structured phase supports `hessianInit = "gn"` and
  `qnMemory = 0` only.

  `hessianInit`

  :   Seed of the approximation: `"gn"` (default) the Gauss-Newton
      Hessian at `parinit`; `"identity"` the identity matrix, after
      which only gradients of the objective are requested until a
      reseed; `"exact"` the exact Hessian at `parinit`, then gradients
      only. `"exact"` requires `deriv2 = TRUE` in a call, see
      `derivMode` in
      [`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md).
      In a first phase of source `"gn"`, the first step uses the exact
      Hessian at `parinit` with `"exact"`.

  `hessianReseed`

  :   `"never"` (default): a stalled quasi-Newton phase, or one whose
      trust radius collapses, stops. `"stall"`: it continues from a
      fresh Hessian at the current iterate, the exact one with
      `hessianInit = "exact"` and the Gauss-Newton one otherwise,
      provided the iterate moved since the last reseed. The result
      reports the count as `nReseed`.

  `qnMemory`

  :   Number of stored `(s, y)` pairs. Default `0`: all updates
      accumulate on the seed. A positive value recomputes the
      approximation in each iteration from the last `qnMemory` pairs,
      without the seed. On the sparse path, see `sparse`, BFGS applies
      the last `qnMemory` pairs, 10 if it is `0`, to the seed.

  `qnCautious`

  :   A BFGS pair is used only when \\s^\top y \> c\\\|s\|\\\|y\|\\ with
      \\c\\ = `qnCautious`. Default `1e-8`, `0` disables the test; also
      applies to `"sbfgs"`, not to the SR1 methods. The result reports
      the rejected pairs as `qnSkipped`.

  `qnRejected`

  :   Whether an SR1 method also updates from a rejected trial point.
      Default `TRUE` for a phase whose source is `"sr1"`, `"ssr1"` or
      `"gnssr1"`, `FALSE` otherwise.

  `qnScaling`

  :   `"none"` (default) or `"residual"`: `"sbfgs"` and `"ssr1"` scale
      the correction with the residual norm, the norm of the derivatives
      of the value in the predictions and sigmas of the data, or the
      square root of the value for an objective without data rows, so it
      vanishes with the residuals (Huschens). Used by these two methods
      only.

  `qnHybridTol`

  :   Threshold of the switch of `"gnsbfgs"` and `"gnssr1"`: below it
      the model is the Gauss-Newton Hessian. Default `1e-6`.

  `qnHybridShift`

  :   `TRUE` adds the residual norm times the identity to the
      Gauss-Newton Hessian on the Gauss-Newton branch of `"gnsbfgs"` and
      `"gnssr1"` (Zhou and Chen). Default `FALSE`.

- stepControl:

  List of step and acceptance settings, merged into the defaults.

  `thetaMax`

  :   Smallest fraction of the distance to a bound a step may use. The
      fraction is `max(thetaMax, 1 - m)`, below 1, with `m` the
      first-order optimality measure. Default `0.99995`.
      `boundary = "reflective"` only.

  `nonmonotone`

  :   Zhang-Hager relaxation in `[0, 1)`: a step is assessed against a
      weighted average of past objective values and may increase the
      objective. Default `0`, monotone.

  `acceptance`

  :   Multiple shooting only: `"filter"` (default), the filter of
      Fletcher and Leyffer on objective and gap size; `"merit"`, the l2
      exact penalty; `"natural"`, Bock's natural level function, which
      requires `hessianMethod = "gn"`, a fixed sigma and no error model.

  `twoPhase`

  :   Multiple shooting only: if `TRUE`, the parameters are first fitted
      with the node values held fixed, then the node layout is
      recomputed and the node values are released. Default `FALSE`.

  `restore`

  :   Multiple shooting only: if `TRUE`, a run with repeatedly rejected
      steps and open gaps enters a restoration phase, at most five
      times. Default `FALSE`.

  `regularize`

  :   Multiple shooting only: directions of the condensed problem with a
      singular value below `regularize` times the largest are held fixed
      in a step. Default `0`, off. With `acceptance = "natural"`
      directions below `1e-7` are always held fixed.

  `soc`

  :   Multiple shooting only: if `TRUE`, a rejected step whose gaps did
      not close as predicted is repeated once with a second-order
      correction. Default `TRUE`.

  `anneal`

  :   Multiple shooting only: if `TRUE`, the run first minimizes the
      objective plus an increasing penalty on the gaps, then enforces
      continuity. Requires forward sensitivities and is skipped without
      them. Default `TRUE`.

  `trustL1` uses `thetaMax` only.

- minimize:

  If `TRUE` (default) minimize, if `FALSE` maximize.

- blather:

  If `TRUE`, the result also contains the per-iteration trace listed
  under Value. Default `FALSE`.

- printIter:

  If `TRUE`, print the number of the evaluation and the objective value
  at each evaluation. Default `FALSE`.

- traceFile:

  Path of a CSV file written with one row per evaluation: the number of
  the evaluation (column `Iteration`), objective value and parameters.
  Default `NULL`, no file.

- sparse:

  `"auto"` (default), `TRUE` or `FALSE`. `TRUE` calls `objfun` with
  `hessian = "sparse"` and solves every subproblem on sparse Cholesky
  factors of the returned `Matrix`, a low-rank part `lowrank` (see
  [`objlist()`](https://dmodverse.github.io/dMod2/reference/objlist.md))
  included; on the Hessian of the objective the steps equal those of the
  dense path up to rounding errors. It requires `hessianMethod` `"gn"`
  or `"exact"`, or `"bfgs"` with `qnControl$hessianInit = "gn"`, in
  every phase, and `boundary = "reflective"`. A BFGS phase there is
  limited-memory BFGS: the Hessian of the objective at the start of the
  phase plus the compact correction of the last `qnMemory` pairs (Byrd,
  Nocedal and Schnabel 1994), a low-rank part of rank twice the number
  of pairs. `"auto"` selects the sparse path if every phase uses the
  Hessian of the objective, outside multiple shooting, for at least
  `parameters` entries of `parinit` and a step cheaper than the dense
  one at `parinit`; the settings are read from
  `getOption("dMod2.sparseAuto")`, see
  [dMod2-package](https://dmodverse.github.io/dMod2/reference/dMod2-package.md).

- ...:

  Further named arguments passed to `objfun`.

- mu:

  Named numeric vector of reference values for the L1-penalized
  parameters. Names must be a subset of `names(parinit)`; only the named
  parameters receive a penalty. With `boundary = "reflective"` each must
  lie strictly inside `[parlower, parupper]`. Defaults to a zero vector
  covering all of `parinit`.

- one.sided:

  Logical. If `TRUE`, the penalty is one-sided,
  `lambda * max(0, mu - p)`: only values below `mu` are penalized.
  Otherwise it is the symmetric `lambda * |p - mu|`.

- lambda:

  Strength of the L1 penalty. Either a scalar (broadcast to all entries
  of `mu`) or a named numeric aligned with `mu`.

- gate:

  Character, names in `mu` whose penalty is the gate `lambda * (p - mu)`
  with `p >= mu`: the parameter can attain `mu` exactly and leaves it
  only upward. Starting values below `mu` are set to `mu`. Requires
  `boundary = "reflective"`.

- fuse:

  List of fusion blocks. A block penalizes
  `lambda * sum_{i<j} w_ij |p_i - p_j|` over the parameters of the
  block, plus `lambda * w_ia |p_i - a|` toward an optional anchor `a`.
  Parameters with equal values are updated jointly and separate again if
  the data support different values. A block is a character vector of
  parameter names or a list with `pars`, and optionally `lambda`
  (default: the scalar `lambda`), `anchor` (default none) and `weights`,
  an `(m+1) x (m+1)` matrix whose last row and column refer to the
  anchor (default all 1). Fused parameters must not appear in `mu`; if
  `fuse` is given and `mu` is not, `mu` is empty. Requires
  `boundary = "reflective"`.

## Value

A list of class `trustfit` with components

- `argument`:

  Named numeric, the best iterate.

- `value`, `gradient`, `hessian`:

  Objective value, gradient and model Hessian at `argument`.

- `iterations`:

  Number of iterations.

- `neval`:

  Number of objective evaluations.

- `qnEval`:

  Number of evaluations in quasi-Newton phases.

- `qnSkipped`:

  Pairs rejected by the cautious test, and in a structured phase pairs
  that left the correction unchanged.

- `nSwitch`:

  Number of handovers between phases.

- `phaseIterations`:

  Named integer, the iterations of each phase run, in run order and
  named after the phase. The sum is `iterations` without the iteration
  that ends the run on failed evaluations and without the iterations
  that reseed instead of taking a step.

- `phaseSweep`:

  Named character, the sweep of each element of `phases`, present when
  `phases` is set and in the default hybrid.

- `nReseed`:

  Number of reseeds by `qnControl$hessianReseed = "stall"`, which allows
  each run of a phase the same number.

- `hybridGN`:

  Accepted steps of a `"gnsbfgs"` or `"gnssr1"` phase after which the
  model is the Gauss-Newton Hessian.

- `evalBySource`:

  Named integer, evaluations per Hessian source.

- `converged`:

  Logical.

- `atBound`:

  Named logical, the parameters held by a bound.

- `stopReason`:

  The test that ended the run, see section Convergence.

With `blather = TRUE` the list also contains the matrices `argpath`
(accepted iterates) and `argtry` (trial points), one row per iteration,
and the per-iteration vectors `steptype`, `stepback`, `accept`, `r`
(radius), `rho` (ratio of actual to predicted reduction), `valpath`,
`valtry`, `preddiff`, `stepnorm` and, with `boundary = "reflective"`,
`hessianSource`, which is `"gn"` for an iteration of a hybrid method on
the Gauss-Newton Hessian.

`boundary = "clip"` returns only `argument`, `value`, `gradient`,
`hessian`, `iterations`, `converged`, `atBound` and `stopReason`, plus
the trace.

On the sparse path, see `sparse`, `hessian` is a sparse `Matrix`, and
`lowrank` is present if the objective returns one or a BFGS phase adds
the correction: the Hessian is then `hessian` plus the low-rank part.

`trustL1` returns a list without class with `argument`, `value`,
`gradient`, `hessian`, `iterations`, `converged`, `atBound` and
`stopReason`, plus the trace without `hessianSource`. `value` and
`gradient` include the penalty, whose gradient is set to zero on a kink;
`hessian` is that of `objfun`.

A multiple-shooting run returns `argument`, `value`, `gradient`,
`hessian`, `iterations`, `neval`, `qnSkipped`, `converged`,
`stopReason`, `atBound` and a list `multipleShooting` with the final
`nodes`, the `gaps` per condition, their scaled size `violation`, the
counts `nRelaxed` (iterations with a node step below the full one),
`nSOC` (accepted second-order corrections), `nSplit` (segments cut),
`nRestore` (restoration phases) and `nStages` (annealing stages), the
`cuts`, the `acceptance` and `sweep` used, `mu` (merit) or `filterSize`
(filter), and `trace` when `blather = TRUE`.

## Default method

Without `hessianMethod`, `phases`, `switches` and a `sweep` in `...`,
`trust` runs the hybrid method of Fides (Fröhlich and Sorger 2022):
Gauss-Newton until the trust radius has been constant for 20 consecutive
iterations, then BFGS for the remainder of the run. The BFGS
approximation is initialized with the Gauss-Newton Hessian at `parinit`,
made positive definite, and updated with every accepted step of the
Gauss-Newton phase. The trust radius is retained at the switch. The
corresponding phases are

    list(gn = list(hessianMethod = "gn", radiusStall = 20, onStop = "end"),
         bfgs = list(hessianMethod = "bfgs", sweep = "forward", keepRadius = TRUE,
                     qnControl = list(hessianInit = "tracked")))

The run is Gauss-Newton alone, as with `hessianMethod = "gn"`, where
phases are not available (multiple shooting, `boundary = "clip"`) and on
the sparse path, see `sparse`.

## Box bounds

`boundary = "reflective"` (default) uses the interior
trust-region-reflective scheme of Coleman and Li. Iterates stay strictly
inside the box and never attain a bound exactly; `atBound` in the result
indicates the parameters held by a bound.

`boundary = "clip"`: active-set reduction with componentwise clipping,
with a single `"gn"` phase. The run stops when a trial point, accepted
or not, changes the value by less than `ftol` or has a predicted
reduction below `mtol`, both reported as `stopReason = "fvalue"`.
`gtol`, `xtol`, `rmin` and stagnation are not tested; three failed
evaluations in a row end the run with `stopReason = "iterlim"`.

## Convergence

With `boundary = "reflective"` the run stops as soon as one of the
following criteria is satisfied. The gradient test is evaluated at the
current iterate; the value and step tests apply only to an accepted
step, the model test also to a rejected Newton step from inside the
trust region.

- `gtol`: the first-order optimality measure \\\max_i \|v_i g_i\|\\ is
  at most `gtol`, with \\v_i\\ the distance to the bound in the descent
  direction \\-g_i\\, 1 if that bound is infinite. Without bounds it is
  \\\max_i \|g_i\|\\.

- `ftol`: \\\|f - f\_{\mathrm{try}}\| \<\\ `ftol`.

- `mtol`: the predicted reduction \\\|g^\top p + \frac{1}{2} p^\top H
  p\| \<\\ `mtol`.

- `xtol`: the step norm is below `xtol`.

- stagnation: the objective is constant within `ftol` over five
  consecutive rejected steps.

- `rmin`: the trust radius is below `rmin`, or a step no longer changes
  the parameters in floating point. Reports `converged = FALSE`.

A `"gradient"`, `"fvalue"` or `"preddiff"` stop that ends the run
additionally requires that the full Newton step of the model at the
current iterate predicts a decrease of at most `mtol`, \\\frac{1}{2}
g^\top H^{+} g \le\\ `mtol`, in the variables scaled for the bounds.
\\H^{+}\\ is the pseudoinverse of the positive part of \\H\\ in the
eigenbasis; with `sparse = TRUE` the decrease is computed from the
factorization of \\H\\ where \\H\\ is positive definite and from the
dense eigendecomposition otherwise. `trustL1` applies the same condition
to the model of the coordinates not held at a kink. If the condition is
violated, the stop is deferred and the run continues, within `iterlim`;
`mtol = 0` disables the condition. If a continued run then terminates on
the radius without an accepted step that changes the value by `ftol` or
more, the deferred stop is reported, with `converged = TRUE`: the
decrease predicted by the model is below the resolution of the
objective.

`stopReason` in the result names the test that ended the run:
`"gradient"`, `"fvalue"`, `"preddiff"`, `"step"`, `"stagnation"`,
`"radius"`, `"objfun"` (three failed evaluations in a row, ten with
multiple shooting) or `"iterlim"`. Stagnation reports `converged = TRUE`
if the full Newton step predicts a decrease of at most `mtol`, here with
the absolute values of negative eigenvalues of \\H\\, or if a stop was
deferred as described above, and `converged = FALSE` otherwise.

Only `gtol` tests first-order optimality. While `switches` remain, see
`phases`, an `"fvalue"`, `"preddiff"`, `"step"` or `"stagnation"` stop
initiates the next phase instead of ending the run. In a quasi-Newton
phase `"fvalue"`, `"preddiff"` and `"step"` do not end the run. A phase
that reaches the `iterlim` of that phase also initiates the next phase;
if no handover remains, the run ends with `stopReason = "iterlim"` and
`converged = FALSE`. The total `iterlim` ends the run in any phase, with
`stopReason = "iterlim"` and `converged = FALSE`.

`argument`, `value`, `gradient`, `hessian` and `atBound` in the result
refer to the best iterate visited, which is the last accepted one when
`stepControl$nonmonotone = 0`.

## Multiple shooting

An objective built by
[`normL2`](https://dmodverse.github.io/dMod2/reference/normL2.md)`(..., multipleShootingControl = )`,
alone or in a sum, is optimized by multiple shooting with the same
controls. Not available in this case: `hessianMethod = "exact"` and the
structured methods, more than one phase, `switches`,
`qnControl$hessianInit = "exact"`, `qnControl$hessianReseed`,
`qnControl$qnMemory`, `stepControl$nonmonotone`, `boundary = "clip"`,
`minimize = FALSE` and `traceFile`. The run reports `converged = TRUE`
only if the scaled gaps between the segments are below
`tolControl$ctol`. The stopping criteria are those of section
Convergence, with the full step of the condensed model as the Newton
step; stagnation additionally requires gaps constant within `ctol`. The
method is described in the methods article [Multiple
shooting](https://dmodverse.github.io/dMod2/articles/methods-multiple-shooting.html).

## References

Byrd, R. H., Nocedal, J. and Schnabel, R. B. (1994). Representations of
quasi-Newton matrices and their use in limited memory methods.
*Mathematical Programming* 63, 129-156.

Coleman, T. F. and Li, Y. (1996). An interior trust region approach for
nonlinear minimization subject to bounds. *SIAM Journal on Optimization*
6(2), 418-445.

Fröhlich, F. and Sorger, P. K. (2022). Fides: Reliable trust-region
optimization for parameter estimation of ODE models. *PLoS Computational
Biology* 18(7), e1010322.

Bock, H. G. (1983). Recent advances in parameter identification
techniques for ODE. In *Numerical Treatment of Inverse Problems in
Differential and Integral Equations*, 95-121. Birkhäuser.

Fletcher, R. and Leyffer, S. (2002). Nonlinear programming without a
penalty function. *Mathematical Programming* 91, 239-269.

Horbelt, W., Timmer, J. and Voss, H. U. (2002). Parameter estimation in
nonlinear delayed feedback systems from noisy data. *Physics Letters A*
299, 513-521.

Voss, H. U., Timmer, J. and Kurths, J. (2004). Nonlinear dynamical
system identification from uncertain and indirect measurements.
*International Journal of Bifurcation and Chaos* 14(6), 1905-1933.

Dennis, J. E., Martínez, H. J. and Tapia, R. A. (1989). Convergence
theory for the structured BFGS secant method with an application to
nonlinear least squares. *Journal of Optimization Theory and
Applications* 61(2), 161-178.

Huschens, J. (1994). On the use of product structure in secant methods
for nonlinear least squares problems. *SIAM Journal on Optimization*
4(1), 108-129.

Zhou, W. and Chen, X. (2010). Global convergence of a new hybrid
Gauss-Newton structured BFGS method for nonlinear least squares
problems. *SIAM Journal on Optimization* 20(5), 2422-2441.

Peifer, M. and Timmer, J. (2007). Parameter estimation in ordinary
differential equations for biochemical processes using the method of
multiple shooting. *IET Systems Biology* 1(2), 78-88.

## See also

[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md)
for multi-start fits,
[profile()](https://dmodverse.github.io/dMod2/reference/profile.md) for
profile likelihoods,
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md) for
the objective, the guide chapter
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.html),
the methods article [Trust-region
optimization](https://dmodverse.github.io/dMod2/articles/methods-trust.html).

## Examples

``` r
rosenbrock <- function(x, ...) {
  a <- x[["a"]]
  b <- x[["b"]]
  list(value = 100 * (b - a^2)^2 + (1 - a)^2,
       gradient = c(a = -400 * a * (b - a^2) - 2 * (1 - a),
                    b = 200 * (b - a^2)),
       hessian = matrix(c(1200 * a^2 - 400 * b + 2, -400 * a, -400 * a, 200),
                        2, 2, dimnames = list(c("a", "b"), c("a", "b"))))
}

fit <- trust(rosenbrock, c(a = -1.2, b = 1), iterlim = 200)
fit$argument
#> a b 
#> 1 1 
fit$stopReason
#> [1] "fvalue"

# With an upper bound on a
fit <- trust(rosenbrock, c(a = -1.2, b = 1), parupper = c(a = 0.5),
             iterlim = 200)
fit$atBound
#>     a     b 
#>  TRUE FALSE 

# Gauss-Newton, then BFGS with a separate budget, then Gauss-Newton again
fit <- trust(rosenbrock, c(a = -1.2, b = 1), iterlim = 200,
             phases = list(list(hessianMethod = "gn"),
                           list(hessianMethod = "bfgs", iterlim = 50)),
             switches = 2)
fit$phaseIterations
#>   gn bfgs 
#>   26    0 
fit$evalBySource
#>      gn    bfgs     sr1   exact   sbfgs    ssr1 gnsbfgs  gnssr1 
#>      27       0       0       0       0       0       0       0 
```
