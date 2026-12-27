# Implicit Parameter Transformation

Solves \\f(x, p) = 0\\ for the states \\x\\ by pseudo-transient
continuation
([`cppDE::ptc()`](https://dmodverse.github.io/cppDE/reference/ptc.html))
and returns a
[parfn](https://dmodverse.github.io/dMod2/reference/parfn.md) with
sensitivities from the implicit function theorem.

## Usage

``` r
Pimpl(
  trafo,
  parameters = NULL,
  forcings = NULL,
  condition = NULL,
  keepRoot = TRUE,
  flow = inherits(trafo, "eqnlist"),
  compile = FALSE,
  modelname = NULL,
  verbose = FALSE,
  derivMode = "forward",
  controlsPTC = list(),
  outdir = .dmodOutdir()
)
```

## Arguments

- trafo:

  Named character,
  [eqnvec](https://dmodverse.github.io/dMod2/reference/eqnvec.md) or
  [eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md)
  defining \\f\\, in the language of
  [cppDE::expressions](https://dmodverse.github.io/cppDE/reference/expressions.html).

- parameters:

  Outer parameter names. For an
  [eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md) the
  totals \\T\\ of the conserved quantities are added. States named here
  are fixed at the given value and not solved for. A state whose
  right-hand side is `"0"` becomes a parameter.

- forcings:

  Forcing names, set to 0. Default `NULL`.

- condition:

  `NULL` (default) for a transformation valid in every condition, or the
  name of the condition it belongs to.

- keepRoot:

  If `TRUE` (default), roots are stored, and repeated calls with the
  same values return the stored root.

- flow:

  If `TRUE`, \\\dot{x} = f(x, p)\\ and a stable steady state is
  returned. If `FALSE`, any regular root. Default `TRUE` for an
  [eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md),
  else `FALSE`.

- compile:

  Logical. `TRUE` compiles immediately, `FALSE` (default) defers
  compilation to
  [`compile()`](https://dmodverse.github.io/dMod2/reference/compile.md).

- modelname:

  Base name of the generated files, default `NULL`, which is
  `"impl_parfn"`, followed by `_<condition>`.

- verbose:

  Logical. Print the compiler output, default `FALSE`.

- derivMode:

  The derivatives to build, one or more of `"forward"` (default),
  `"reverse"`, `"forward-forward"` and `"forward-reverse"`, or `"none"`,
  as in
  [`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md).
  The reverse directions are computed from the forward ones: `"reverse"`
  builds the Jacobian, `"forward-reverse"` the second derivatives, as
  `"forward-forward"` does. Requesting a derivative that was not built
  is an error.

- controlsPTC:

  Named list of solver controls; missing entries are set to the default,
  unknown entries are an error:

  `reltol`, `abstol`

  :   Convergence tolerances, default `1e-10`, `1e-14`.

  `flowTol`

  :   Relative local error per pseudo-time step, default `1`.

  `maxit`

  :   Iterations per start, default `ceiling(70 * log(n + 1))` for `n`
      states.

  `dtInit`

  :   Initial pseudo-time step relative to the fastest rate, default
      `1e-2`.

  `positive`

  :   Keep states positive, default `TRUE`.

  `stability`

  :   Require a stable root if `flow = TRUE`, default `TRUE`; if no
      start converges to one, the evaluation fails. With `FALSE` an
      unstable root is returned, for which a
      [`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md)
      term increases further.

  `stabilityTol`

  :   With `stability`, a root is classified as stable if the real part
      of the leading eigenvalue on the manifold of the conserved
      quantities is at most the larger of `1e-8` times the largest
      eigenvalue modulus there, the precision of the eigenvalues, and
      `stabilityTol`, an absolute value in the units of the rates;
      default `0`. A positive value accepts a steady state whose
      instability is slow compared to the time scale of interest, as
      near a Hopf bifurcation. The term of
      [`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md)
      equals the weight at `stabilityTol`.

  `nStarts`

  :   Number of random starts after the deterministic ones, default
      `20`.

  `startRange`

  :   Range of a random start, drawn uniformly per state on
      `startScale`, default `c(-5, 5)`.

  `startScale`

  :   `"log10"` or `"linear"`, default `"log10"` if `positive` and
      `"linear"` otherwise.

  `seed`

  :   Seed of the random starts, default `1`. The starts depend on the
      seed and the values; the global RNG is not used.

  `warmStart`

  :   Use the last root of the same condition and the same start values
      as the first start, default `TRUE`.

- outdir:

  Directory for the generated files, default
  `getOption("dMod2.outdir")`, else the working directory.

## Value

A [parfn](https://dmodverse.github.io/dMod2/reference/parfn.md), called
as `p(pars, ...)`, see section Calling a dMod function.

## Details

Conserved quantities of an
[eqnlist](https://dmodverse.github.io/dMod2/reference/eqnlist.md) enter
as \\C x = T\\. States without influx are 0. A state whose reactions all
vanish with them is a resting state: the value is taken from `pars`, or
0 if `pars` has none, and the state is not among the parameters.

The starts are, in this order, the last root of the same condition and
the same states in `pars` (`warmStart`), the states in `pars` with
missing ones at 1, all states at 1, and `nStarts` random starts. With
`flow = TRUE` the result is the stable root to which the flow converges.
If all starts fail, an error is raised. Every start converges to
`reltol` and `abstol`. The root therefore depends on previous calls only
within these tolerances, provided that the starts reach only one root
for the given parameters.

Identical values are solved once, also across conditions, and conditions
are solved in parallel with the cores of the evaluation. `keepRoot` and
`controlsPTC` can be changed with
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

[`Pexpl()`](https://dmodverse.github.io/dMod2/reference/Pexpl.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md); the guide
chapter [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.html).

## Examples

``` r
# \donttest{
## Steady state of A <-> B; the total of A and B enters as a parameter
r <- addReaction(NULL, "A", "B", "k1*A")
r <- addReaction(r, "B", "A", "k2*B")
p <- Pimpl(r, condition = "C1", compile = TRUE,
           modelname = "Pimpl_example", outdir = tempdir())
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC -fopenmp]
#> using C++ compiler: g++ [-O2 -DNDEBUG -w -fPIC -fopenmp]
getParameters(p)
#> [1] "k1"      "k2"      "total_1"
pars <- setNames(c(1, 0.5, 3), getParameters(p))
out <- p(pars)
out$C1
#> Parameter vector:
#>         A :       1
#>         B :       2
#>        k1 :       1
#>        k2 :     0.5
#>   total_1 :       3
#> 
#> Attributes:
#>   deriv  : 5 x 3 matrix
#>   deriv2 : <none>
#>   fixed  : <none>
attr(out$C1, "deriv")
#>                 k1        k2   total_1
#> A       -0.6666667  1.333333 0.3333333
#> B        0.6666667 -1.333333 0.6666667
#> k1       1.0000000  0.000000 0.0000000
#> k2       0.0000000  1.000000 0.0000000
#> total_1  0.0000000  0.000000 1.0000000
# }
```
