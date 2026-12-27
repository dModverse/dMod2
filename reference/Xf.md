# Prediction Function of an ODE Model without Sensitivities

Constructs a prediction function from an
[`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md).
The function integrates the states only. States missing from `pars`
start at 0, so further quantities, such as fluxes, can be integrated by
adding them to the equations.

## Usage

``` r
Xf(odemodel, ...)

# S3 method for class 'deSolve'
Xf(
  odemodel,
  forcings = NULL,
  events = NULL,
  condition = NULL,
  options = list(),
  fcontrol = NULL,
  ...
)

# S3 method for class 'cppDE'
Xf(
  odemodel,
  forcings = NULL,
  events = NULL,
  condition = NULL,
  options = list(),
  ...
)
```

## Arguments

- odemodel:

  An
  [`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md).
  The backend of the model determines the method.

- ...:

  Not used; an argument not named here is an error.

- forcings, events, condition:

  As in [`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md).

- options:

  Named list of solver options, as `options` of
  [`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md); see
  section Solver options there. On the `deSolve` backend `method`
  defaults to `"lsoda"`.

- fcontrol:

  `deSolve` backend only, as in
  [`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md).

## Value

A [prdfn](https://dmodverse.github.io/dMod2/reference/prdfn.md), called
as `x(times, pars, fixed = NULL)`, returning a
[prdlist](https://dmodverse.github.io/dMod2/reference/prdlist.md)
without derivatives; the other arguments of section Calling a dMod
function are accepted and ignored, except `deriv2 = TRUE`, which is an
error. `forcings` and `options` can be changed with
[`controls()`](https://dmodverse.github.io/dMod2/reference/controls.md).

## Calling a dMod function

The leading arguments depend on the class and are matched by position or
by name:

- prediction function: `x(times, pars, ...)`, returning a
  [prdlist](https://dmodverse.github.io/dMod2/reference/prdlist.md);

- observation function: `g(out, pars, ...)` with a
  [prdlist](https://dmodverse.github.io/dMod2/reference/prdlist.md)
  `out`, returning a
  [prdlist](https://dmodverse.github.io/dMod2/reference/prdlist.md);

- parameter transformation: `p(pars, ...)`, returning a list with one
  [parvec](https://dmodverse.github.io/dMod2/reference/parvec.md) per
  condition;

- objective function: `obj(pars, ...)`, returning an
  [objlist](https://dmodverse.github.io/dMod2/reference/objlist.md).

`pars` is a named numeric vector. If it has a `deriv` attribute, as the
output of a parameter transformation does, the derivatives are taken
with respect to the parameters of that attribute. A composition is
called according to the resulting class: `g * x * p` is a prediction
function, `(g * x * p)(times, pars)`.

The other arguments are named:

- `fixed`: named numeric vector of parameters that enter the evaluation
  without derivatives. Default `NULL`.

- `deriv`: `TRUE` (default) returns first derivatives with respect to
  `pars`. Every function of the chain has to be built with
  `derivMode = "forward"`, see
  [`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
  [`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md) and
  [`P()`](https://dmodverse.github.io/dMod2/reference/P.md).

- `deriv2`: `TRUE` returns second derivatives as well. Default `FALSE`.
  Every function of the chain has to be built with
  `derivMode = "forward-forward"`.

- `hessian`: objective functions only, see the table below. Default
  `NULL`.

- `sweep`: objective functions only. `"forward"` (default) propagates
  the sensitivities through the chain; `"reverse"` computes the gradient
  in one backward pass, whose cost does not grow with the number of
  parameters. `"reverse"` requires every function of the chain to be
  built with `derivMode = "reverse"`, and with `"forward-reverse"` for
  `deriv2 = TRUE`.

- `conditions`: character vector, the conditions to evaluate. Default:
  all conditions of the function.

- `env`: environment for intermediate results. Default `NULL`, a new
  one. An objective function stores the prediction there as `prediction`
  and returns the environment as attribute `env`.

- `cores`: number of threads for the ODE solves and the residual kernel.
  Default `getOption("dMod2.cores", 1L)`.

Prediction, observation and parameter functions accept `hessian` and
`sweep` without effect. With `deriv = TRUE`, the Hessian returned by an
objective function is:

|             |                |                      |                      |
|-------------|----------------|----------------------|----------------------|
| `sweep`     | `hessian`      | `deriv2 = FALSE`     | `deriv2 = TRUE`      |
| `"forward"` | `NULL`, `TRUE` | Gauss-Newton         | exact                |
| `"forward"` | `FALSE`        | none                 | none, with a warning |
| `"reverse"` | `NULL`         | none                 | exact                |
| `"reverse"` | `TRUE`         | none, with a warning | exact                |
| `"reverse"` | `FALSE`        | none                 | none, with a warning |

`hessian = "sparse"` returns the Gauss-Newton Hessian of the forward
sweep as a sparse `Matrix`, assembled from the blocks of the conditions;
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)
factorizes it where the argument `sparse` selects the sparse path, and
[`vcov()`](https://dmodverse.github.io/dMod2/reference/vcov.objlist.md)
solves it for the columns of `which`.

`hessian = "expected"` returns, in place of the Gauss-Newton Hessian of
the forward sweep, the expected (Fisher) information of the likelihood:
`2 / sigma^2` in the prediction and `4 / sigma^2` in sigma per data
point, positive semidefinite also where an error model depends on the
parameters. The Gauss-Newton Hessian contains the exact curvature of the
loss in the prediction and sigma, which is indefinite in this case and
exposes saddle points to the optimizer.

With `deriv = FALSE`, an objective function returns the value only.

## See also

[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md),
[`controls()`](https://dmodverse.github.io/dMod2/reference/controls.md)

## Examples

``` r
# \donttest{
f <- eqnvec(A = "-k1*A", B = "k1*A - k2*B")
model <- odemodel(f, modelname = "Xf_AB", outdir = tempdir())
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC -fopenmp]
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC -fopenmp]

## States alone, without sensitivities
x <- Xf(model)
pred <- x(seq(0, 10, 0.1), c(A = 1, B = 0, k1 = 0.5, k2 = 0.2))
plot(pred)

# }
```
