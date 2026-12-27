# 3. Sensitivities

dMod2 computes derivatives of the
[objective](https://dmodverse.github.io/dMod2/articles/methods-profiles.html#def-objective)
exactly from the ODE
[sensitivities](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-sensitivity)
and the chain rule through every [function
object](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-chain-gxp).
Code: `sensitivities.R`; details: [Methods \> Sensitivities and
Hessians](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.md).

`derivMode` of
[`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md) and
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md)
determines the derivatives for which a function object is built:
`"forward"`, `"reverse"`, `"forward-forward"`, `"forward-reverse"`, or
`"none"`. The arguments `deriv`, `deriv2` and `sweep` of a call select
the derivatives that are computed in the call. A request for a
derivative that was not built results in an error.

## Forward sensitivities

The default is `derivMode = "forward"`:
[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md) integrates
\\\partial x / \partial \theta\\ together with the states, and the
objective returns the gradient and the [Gauss-Newton
Hessian](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#gauss-newton-with-an-error-model).
`sensErrCon` in `optionsSens` determines whether the sensitivities are
included in the error test (default `TRUE`).

## Forward over forward

`derivMode = "forward-forward"` in
[`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md) and
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md) builds
second-order sensitivities, and a call with `deriv2 = TRUE` returns the
[exact
Hessian](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#forward-over-forward)
from them. The number of equations increases quadratically with the
number of parameters (guide model: 63). The method is therefore suited
to small models such as those of [Nonlinear mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md).

## Reverse sweep

One backward sweep of the
[adjoint](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-adjoint)
system yields the gradient at a computational cost independent of the
number of parameters ([Methods \> Reverse
sweep](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#reverse-sweep)).
The function objects are built with
`derivMode = c("forward", "reverse")` and called with
`sweep = "reverse"`.
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md)
propagates the sweep through the [Jacobian of the
root](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#derivatives-of-the-root).
Both passes use only the solver settings in `options`, whereas solves
with sensitivities use `optionsSens` merged over `options`. In
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md) the
sweep is specified per
[phase](https://dmodverse.github.io/dMod2/articles/methods-trust.html#hessian-phases):

``` r

fit <- trust(obj, start,
             phases = list(list(hessianMethod = "gn"),
                           list(hessianMethod = "sr1", sweep = "reverse")))
fit$phaseSweep
```

If `sweep` is not specified, `"bfgs"` and `"sr1"` (quasi-Newton updates)
phases use the reverse sweep whenever the objective supports it.
Gauss-Newton requires forward sensitivities: a `"gn"` phase with
`sweep = "reverse"` results in an error. `"exact"` with
`sweep = "reverse"` and `deriv2 = TRUE` uses forward over reverse.

By default, the backward sweep uses the step grid of the [value
pass](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-value-pass).
On the cppDE backend the accuracy is controlled by `optionsReverse` of
[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md), see
[`cppDE::adjointControl()`](https://dmodverse.github.io/cppDE/reference/adjointControl.html):

``` r

x <- Xs(model, options = list(atol = 1e-8, rtol = 1e-6),
        optionsReverse = list(refine = TRUE, gradtol = 1e-3))
controls(x, name = "optionsReverse") <- list(refine = FALSE)   # the grid of the value pass again
```

| entry | controls |
|----|----|
| `refine` | `TRUE`: each sweep step must satisfy the error test of the solve, otherwise it is repeated in substeps |
| `gradtol` | absolute tolerance for the share of each step in the gradient |

With `refine`, the value and `chi2` include the change to the refined
trajectory. This change is returned in the attribute `correction`
([Methods \> Accuracy of a reverse
gradient](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#accuracy-of-a-reverse-gradient)).

## Forward over reverse

Forward over reverse computes the exact Hessian without second-order
sensitivities, one column per parameter ([Methods \> Forward over
reverse](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#forward-over-reverse)).
The function objects are built with
`derivMode = c("forward", "reverse", "forward-reverse")` and called with
`sweep = "reverse", deriv2 = TRUE`.
[FOCEI](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#def-focei)
in [Nonlinear mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md) uses
this method for [directional second
derivatives](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#second-derivatives-along-directions).

## ODE backends

`odemodel(backend = )` selects the solver:

| backend | solver | forward | fwd/fwd | reverse | fwd/rev | use |
|----|----|----|----|----|----|----|
| `"cppDE"` (default) | C++: BDF/NDF, Adams, Rosenbrock, Tsitouras | duals | duals | [discrete adjoint](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#def-discrete-adjoint) | yes | all models |
| `"Sundials"` | CVODES, [`cppDE::cvode()`](https://dmodverse.github.io/cppDE/reference/cvode.html) | CVODES | no | CVODES ASA | no | first-order derivatives |
| `"deSolve"` | `lsodes`, cOde | sens. equations | no | no | no | dMod models |

The cppDE documentation describes
[stepping](https://dmodverse.github.io/cppDE/articles/methods-stepping.html),
[CVODES](https://dmodverse.github.io/cppDE/articles/methods-cvode.html)
and
[benchmarks](https://dmodverse.github.io/cppDE/articles/benchmarks.html)
against CVODES.

## Costs on the guide model

`sensitivities.R` evaluates the data term of [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.md) at
the best fit of
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.md);
the results are loaded from `Results/sensitivities.rds`.

``` r

# the chain and objective of model.R once more, every function object with the reverse sweep and
# second derivatives; Pimpl() passes the reverse sweep through the Jacobian of the root
dm <- c("forward", "reverse", "forward-forward", "forward-reverse")
modelR <- odemodel(reactions, events = events, modelname = "oppelt_rev_ode",
                   derivMode = dm, compile = FALSE)
xR <- Xs(modelR, options = list(atol = 1e-10, rtol = 1e-8))
gR <- Y(observables, xR, modelname = "oppelt_rev_obs", compile = FALSE, derivMode = dm)
eR <- Y(errors, gR, modelname = "oppelt_rev_err", compile = FALSE, derivMode = dm)
pSSR <- Pimpl(reactions, modelname = "oppelt_rev_ss", compile = FALSE,
              derivMode = "forward-forward", controlsPTC = list(stability = FALSE))
pR <- P(trafo, modelname = "oppelt_rev_par", compile = FALSE, derivMode = dm)
compile(gR, xR, pSSR, pR, eR, output = "oppelt_rev", cores = getOption("dMod2.cores"))
objR <- normL2(data, gR * xR * pSSR * pR, eR) + constraintL2(mu, sigma = sigma) +
  constraintStability(pSSR, pR, width = rampWidth)
```

``` r

s <- readRDS("Results/sensitivities.rds")
```

Relative difference of reverse and forward gradient:

``` r

# the data term, whose gradient the prior balances at the optimum, so that it does not vanish
best <- as.parvec(readRDS("Results/fits.rds"))
dataTerm <- normL2(data, gR * xR * pSSR * pR, eR)
forward <- dataTerm(best, fixed = gauge, sweep = "forward")
reverse <- dataTerm(best, fixed = gauge, sweep = "reverse")
gradients <- data.frame(forward = forward$gradient,
                        reverse = reverse$gradient[names(forward$gradient)])
# the largest deviation relative to the largest entry of the gradient
max(abs(gradients$forward - gradients$reverse)) / max(abs(gradients$forward))
```

``` r

max(abs(s$gradients$forward - s$gradients$reverse)) / max(abs(s$gradients$forward))
#> [1] 0.0003422859
```

Seconds per evaluation, minimum of ten:

``` r

# the shortest of ten evaluations, in seconds
cost <- function(...) {
  args <- c(list(best, fixed = gauge), list(...))
  min(replicate(10, system.time(do.call(dataTerm, args))[["elapsed"]]))
}
timing <- c(value = cost(deriv = FALSE), forward = cost(sweep = "forward"),
            reverse = cost(sweep = "reverse"),
            `forward-reverse` = cost(sweep = "reverse", deriv2 = TRUE))
timing
```

``` r

s$timing
#>           value         forward         reverse forward-reverse 
#>           0.007           0.185           0.024           1.014
```

The cost of forward over reverse corresponds to about 5.5 forward
gradients. Forward over forward, evaluated once:

``` r

# one evaluation of the exact Hessian forward over forward, with second-order sensitivities in all
# pairs of parameters: the time and the peak memory of the process in GB
peak <- function() as.numeric(gsub("\\D", "", grep("^VmHWM", readLines("/proc/self/status"), value = TRUE))) / 2^20
before <- peak()
forwardForward <- system.time(ff <- dataTerm(best, fixed = gauge, sweep = "forward", deriv2 = TRUE))[["elapsed"]]
memory <- c(before = before, forwardForward = peak())
c(seconds = forwardForward, memory)
```

``` r

c(seconds = s$forwardForward, s$memory)
#>        seconds         before forwardForward 
#>     16.0610000      0.6090393      0.7765503
```

Forward over forward requires 16 times the computation time of forward
over reverse and raises the peak memory of the process from 0.6 to 0.8
GB. Relative difference of the two Hessians:

``` r

exact <- dataTerm(best, fixed = gauge, sweep = "reverse", deriv2 = TRUE)$hessian
# the two exact Hessians agree up to the error of the solver
max(abs(ff$hessian[rownames(exact), colnames(exact)] - exact)) / max(abs(exact))
gaussNewton <- forward$hessian[rownames(exact), colnames(exact)]
hessians <- data.frame(exact = sort(eigen(exact, symmetric = TRUE, only.values = TRUE)$values),
                       gaussNewton = sort(eigen(gaussNewton, symmetric = TRUE, only.values = TRUE)$values))
```

``` r

max(abs(s$forwardForwardHessian[rownames(s$exact), colnames(s$exact)] - s$exact)) / max(abs(s$exact))
#> [1] 4.871075e-10
```

Eigenvalues of exact and Gauss-Newton Hessian at the best fit:

``` r

eig <- data.frame(rank = rep(seq_len(nrow(s$hessians)), 2),
                  value = c(s$hessians$exact, s$hessians$gaussNewton),
                  Hessian = rep(c("exact", "Gauss-Newton"), each = nrow(s$hessians)))
ggplot2::ggplot(eig, ggplot2::aes(rank, value, color = Hessian)) +
  ggplot2::geom_point() +
  ggplot2::scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1e-3, base = 10),
                              breaks = c(-1e-1, 0, 1e-2, 1, 1e2, 1e4)) +
  ggplot2::labs(x = "rank", y = "eigenvalue") +
  theme_dMod2()
```

![](guide-sensitivities_files/figure-html/unnamed-chunk-11-1.png)

The smallest eigenvalue is -0.052 for the exact Hessian and -0.025 for
Gauss-Newton.

Reference:
[`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md),
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md),
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md),
[`controls()`](https://dmodverse.github.io/dMod2/reference/controls.md),
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)

[← 2.
Symmetries](https://dmodverse.github.io/dMod2/articles/guide-symmetries.md)
\| [4. Optimization
→](https://dmodverse.github.io/dMod2/articles/guide-optimization.md)
