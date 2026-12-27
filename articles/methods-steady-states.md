# Steady states

A steady state is a state \\x\\ at which the right-hand side \\f\\ of
the ODE \\\dot x = f(x, p)\\ of states \\x\\ and parameters \\p\\
vanishes, a root of \\f\\. A model at rest before a stimulus starts from
a steady state.
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md)
computes the steady state numerically,
[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md)
in closed form. The usage is described in [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.html#steady-state-constraints).

## Conserved quantities

With compartment volumes \\V_i\\, the volume of the compartment that
holds species \\i\\, stoichiometric coefficients \\S\_{ri}\\, the net
number of molecules of species \\i\\ that reaction \\r\\ produces,
negative where it consumes them, the entries of the stoichiometry matrix
\\S\\, and rates \\v_r\\ in a frame of volume \\V\_{c(r)}\\, the
right-hand side is

\\\dot x_i = f_i(x, p) = \frac{1}{V_i} \sum_r S\_{ri}\\ V\_{c(r)}\\
v_r(x, p). \tag{1}\\

Every \\w\\ with \\S w = 0\\ conserves the amount

\\\sum_i w_i V_i x_i \tag{2}\\

by (1), a conserved quantity;
[`conservedQuantities()`](https://dmodverse.github.io/dMod2/reference/conservedQuantities.md)
lists these amounts. In this case \\f(x, p) = 0\\ does not determine
\\x\\ uniquely: every conservation class, the states with given totals,
has separate roots.

## Pseudo-transient continuation

For an `eqnlist`,
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md) adds
the conservation laws \\C(p)\\ x = T\\ of the stoichiometry, which set
the conserved quantities to totals \\T\\ that enter as parameters:

\\G(x, p) = \begin{pmatrix} f(x, p) \\ C(p)\\ x - T \end{pmatrix} = 0 .
\tag{3}\\

Equations given as an `eqnvec` or character vector provide no
stoichiometry and must therefore determine \\x\\ without additional
conservation laws.

- `flow = TRUE`, the default for an `eqnlist`: pseudo-transient
  continuation, implicit Euler steps of \\\dot x = f(x, p)\\ on the
  conservation manifold, the affine subspace \\C x = T\\ that a
  trajectory never leaves. The pseudo-time step grows as the residual
  falls, so the solver follows the flow far from the root and approaches
  Newton’s method near it. The root is tested for
  [stability](#stability).
- `flow = FALSE`, the default otherwise: damped Newton steps to any
  regular root, without stability test. The equations need not be the
  right-hand side of an ODE.

The solver is cppDE’s `ptc()` ([step, convergence and stability
tests](https://dmodverse.github.io/cppDE/articles/methods-ptc.html)).

## Derivatives of the root

From \\G(x(p), p) = 0\\ for all \\p\\, the implicit function theorem
yields

\\\frac{\partial G}{\partial x}\\ \frac{\partial x}{\partial p} =
-\frac{\partial G}{\partial p}, \tag{4}\\

which is solvable for \\\partial x / \partial p\\ at a regular root. A
root is regular where the Jacobian \\J = \partial f / \partial x\\
restricted to the conservation manifold, \\N^\top J N\\, is nonsingular,
with the columns of \\N\\ a basis of the kernel \\\ker C\\, the vectors
\\v\\ with \\C v = 0\\, the directions within the conservation class. A
regular root is isolated in the conservation class. Repeated
differentiation of (4) yields the second derivatives,
`Pimpl(derivMode = "forward-forward")`, with the same matrix. A reverse
sweep applies the transpose of the solution \\\partial x / \partial p\\
of (4) ([Sensitivities and
Hessians](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#reverse-sweep)).

## Stability

A resting state is a stable steady state, the state of the model before
a stimulus: every eigenvalue \\\lambda_k\\ of \\J\\ on the conservation
manifold has negative real part. At an unstable root the solver proceeds
along the eigenvector of the leading eigenvalue
([cppDE](https://dmodverse.github.io/cppDE/articles/methods-ptc.html#stability));
the evaluation fails only when no start reaches a stable root.
`controlsPTC = list(stability = FALSE)` returns the unstable root.

[`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md)
penalizes parameter values near or beyond the stability boundary
\\\lambda\_{tol}\\ (`stabilityTol`, default 0). It adds the sum of
squares of the residuals

\\\begin{aligned} \rho_k &= \sqrt{\kappa} \begin{cases} r_k^{3/2}, & r_k
\le 1, \\ 1 + \tfrac{3}{2}(r_k - 1), & r_k \> 1, \end{cases} \\ r_k &=
\frac{\max\bigl(0,\\ \mathrm{Re}\\\lambda_k -
\lambda_0\bigr)}{\lambda\_{tol} - \lambda_0}, \qquad \lambda_0 =
\lambda\_{tol} - \max(d, m s), \end{aligned} \tag{5}\\

with weight \\\kappa\\, the absolute `width` \\d\\ of the ramp and the
`margin` \\m\\ relative to the largest eigenvalue modulus \\s\\. The
term is zero where all real parts lie below \\\lambda_0\\, and an
eigenvalue that reaches \\\lambda\_{tol}\\ adds \\\kappa\\. With the
right and left eigenvectors \\u_k\\, \\v_k\\ of a simple eigenvalue and
(4), the gradient follows from

\\ \frac{\mathrm{d}\lambda_k}{\mathrm{d}p} = \frac{v_k^{\mathsf H}
\bigl(\partial_p J + \partial_x J\\ \mathrm{d}x^\*/\mathrm{d}p\bigr)
u_k} {v_k^{\mathsf H} u_k} , \tag{6} \\

which requires `Pimpl(derivMode = "forward-forward")`; coinciding
eigenvalues enter with their mean real part.

By default the width of the ramp equals the eigenvalue precision. The
boundary therefore affects a trust-region step only at a late stage, and
the iterates can progress slowly along it. A `width` in the units of the
rates avoids this and does not affect a resting state whose slowest mode
decays faster than \\d\\. The term represents a model assumption rather
than data and is excluded from profiles with `stop = "data"` and from
likelihood ratios.

## Analytical steady-state constraints

[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md)
solves \\f(x, p) = 0\\ in closed form
[\[1\]](#ref-rosenblatt2016customized), [\[2\]](#ref-kaschek2019dmod).
The balance of state \\i\\ is the equation \\V_i\\ \dot x_i = 0\\ in
amounts, a sum of flux terms \\S\_{ri} V\_{c(r)} v_r\\. The balances are
solved in three steps:

1.  A state whose balance is linear in the state is solved from that
    balance, influx over outflux rate, unless this leaves a cycle
    without a cut. A cycle is a closed path of the graph with an edge
    from each state to every state in the balance of that state.
2.  Every cycle is assigned a cut, a state that remains a free
    parameter: a state of a conserved quantity, or a state whose balance
    is solved for a rate constant instead.
3.  Each remaining unknown, the pivot, is solved from a combination of
    balances such that the solution is a ratio of sums of positive
    terms.

The solution is thus positive for positive parameters. One state per
conserved quantity remains free, states that are zero in every steady
state are set to 0, and volumes are never solved for. Where no solution
of this form exists, ratios of the fluxes on one side of a balance,
`r_<state>_<j>`, become new parameters of the transformation; if this
does not yield a solution either,
[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md)
returns `0`.

The result, one equation per solved unknown, replaces identity entries
of a parameter transformation, the map from outer to inner parameters
that [`P()`](https://dmodverse.github.io/dMod2/reference/P.md) builds:

``` r

steady <- steadyStates(reactions)
parameters <- getParameters(reactions)
trafo <- define(NULL, "x <- x", x = parameters)
trafo <- insert(trafo, "x <- y", x = names(steady), y = steady)
p <- P(trafo)
```

| argument | effect |
|----|----|
| `givenCQs` | conserved quantities, default from [`customTotals()`](https://dmodverse.github.io/dMod2/reference/customTotals.md) or derived |
| `neglect` | states and parameters never solved for |
| `priority` | states solved first, parameters preferred as pivots |
| `forcings` | forcings, states given as external inputs, held at zero |
| `solveQuadratic` | allow the positive root of a quadratic balance |

[`P()`](https://dmodverse.github.io/dMod2/reference/P.md) and
[`Pexpl()`](https://dmodverse.github.io/dMod2/reference/Pexpl.md)
evaluate the closed form explicitly. This avoids the root search,
convergence failures and a solver tolerance in the objective, and
eliminates one parameter per solved equation. Rosenblatt et al. report
more reliable and faster optimization than with common numerical
implementations [\[1\]](#ref-rosenblatt2016customized).
[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md)
does not test stability. This test is performed by
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md), which
is also required where no closed form of positive sums exists.

Reference:
[`conservedQuantities()`](https://dmodverse.github.io/dMod2/reference/conservedQuantities.md),
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md),
[`steadyStates()`](https://dmodverse.github.io/dMod2/reference/steadyStates.md),
[`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md)

## References

\[1\]

M. Rosenblatt, J. Timmer, and D. Kaschek, “Customized steady-state
constraints for parameter estimation in non-linear ordinary differential
equation models,” *Frontiers in Cell and Developmental Biology*, vol. 4,
p. 41, 2016, doi:
[10.3389/fcell.2016.00041](https://doi.org/10.3389/fcell.2016.00041).

\[2\]

D. Kaschek, W. Mader, M. Fehling-Kaschek, M. Rosenblatt, and J. Timmer,
“Dynamic modeling, parameter estimation, and uncertainty analysis in R,”
*Journal of Statistical Software*, vol. 88, no. 10, pp. 1–32, 2019, doi:
[10.18637/jss.v088.i10](https://doi.org/10.18637/jss.v088.i10).
