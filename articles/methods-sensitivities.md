# Sensitivities and Hessians

The derivatives of the objective are computed from the sensitivities of
the ODE solution by the chain rule through every function object,
without finite differences. Guide:
[Sensitivities](https://dmodverse.github.io/dMod2/articles/guide-sensitivities.md);
integrators: [cppDE](https://dmodverse.github.io/cppDE/).

| sweep                | returns                        |
|----------------------|--------------------------------|
| forward              | gradient, Gauss-Newton Hessian |
| forward over forward | exact Hessian                  |
| reverse              | gradient                       |
| forward over reverse | exact Hessian                  |

## Forward sensitivities

The sensitivities \\S = \partial x / \partial \theta\\ of \\\dot x =
f(x, \theta)\\, \\x(t_0) = x_0(\theta)\\, the derivatives of the
trajectory with respect to the parameters, satisfy

\\\dot S = \frac{\partial f}{\partial x}\\ S + \frac{\partial
f}{\partial \theta}, \qquad S(t_0) = \frac{\partial x_0}{\partial
\theta}, \tag{1}\\

a system of \\n_x n\_\theta\\ additional equations. cppDE evaluates
\\f\\ on dual numbers, which consist of a value part and derivative
parts and whose arithmetic propagates first derivatives exactly by the
chain rule. One tangent (derivative part) is propagated per parameter.
States and tangents are integrated forward in time together, which is
the forward sweep of forward mode differentiation. The step-size control
includes the tangents (`sensErrCon`), so that the sensitivities are as
accurate as the states ([forward
sensitivities](https://dmodverse.github.io/cppDE/articles/methods-forward.html)).
At an event, a jump of the states at a given time or upon a condition,
the tangents are transformed by the saltation matrix of the jump, which
maps the sensitivities before the jump to those after it
([events](https://dmodverse.github.io/cppDE/articles/methods-events.html)).
The chain `g*x*p` consists of the parameter transformation `p`, the
prediction `x` and the observation `g` ([Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.md)).
Every further function object of the chain multiplies the derivatives by
the Jacobian of that object, e.g. \\g_x S + g\_\theta\\ for \\y = g(x,
\theta)\\.

## Gradient and Hessian of the objective

Each data point contributes, up to a constant,

\\\ell_j = r_j^2 + \log \sigma_j^2, \qquad r_j = \frac{g_j -
y_j}{\sigma_j}, \tag{2}\\

the summand of [the data
term](https://dmodverse.github.io/dMod2/articles/methods-objective.html#data-term),
with the residual \\r_j\\, the difference of prediction and data divided
by the standard deviation. For fixed \\\sigma_j\\ and \\J = \partial r /
\partial \theta\\, the gradient is \\2 J^\top r\\ and the Hessian

\\\nabla^2 \sum_j r_j^2 = 2 J^\top J + 2 \sum_j r_j\\ \nabla^2 r_j .
\tag{3}\\

The Gauss-Newton term \\2 J^\top J\\ is positive semidefinite and
requires first-order sensitivities; the second term is relevant for
large residuals or strong nonlinearity.

### Gauss-Newton with an error model

For \\\sigma_j(\theta)\\, the Hessian of \\\ell_j\\ in \\(g_j,
\sigma_j)\\ is

\\L_j = \frac{2}{\sigma_j^2} \begin{pmatrix} 1 & -2 r_j \\ -2 r_j & 3
r_j^2 - 1 \end{pmatrix}, \qquad \det L_j = -\frac{4\\(1 +
r_j^2)}{\sigma_j^4} \< 0. \tag{4}\\

The Gauss-Newton Hessian of
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md) is
\\\sum_j J_j^\top L_j J_j\\, with \\J_j\\ the Jacobian of \\(g_j,
\sigma_j)\\. It uses the exact curvature of \\\ell_j\\ and omits the
second derivatives of \\g_j\\ and \\\sigma_j\\. By (4), \\L_j\\ has one
negative eigenvalue at every residual, and the \\\sigma\sigma\\ entry
\\3 r_j^2 - 1\\ is negative where residuals are small. The matrix is
therefore in general indefinite along directions that change a standard
deviation. The exact Hessian adds the second derivatives of \\g_j\\ and
\\\sigma_j\\, weighted by \\2 r_j / \sigma_j\\ and \\2 (1 - r_j^2) /
\sigma_j\\.

## Forward over forward

Forward over forward applies forward tangents to the forward
sensitivities. A second differentiation of (1) yields \\n_x n\_\theta
(n\_\theta + 1) / 2\\ equations and the exact Hessian. This approach is
suited to small models.

## Reverse sweep

The adjoint or multiplier \\\lambda(t)\\ is the sensitivity of the
objective to a change of the state at time \\t\\. The gradient of the
objective alone is obtained from one reverse sweep, backward in time
from the data to the start, with \\\lambda\\ zero after the last
measurement and the terms \\\ell_j\\ of the data at the measurement
times \\t_j\\,

\\\begin{aligned} \dot\lambda &= -\left(\frac{\partial f}{\partial
x}\right)^{\\\top} \lambda, \qquad \lambda(t_j^-) = \lambda(t_j^+) +
\left(\frac{\partial \ell_j}{\partial x}\right)^{\\\top}, \\
\frac{\mathrm{d}(-2 \log L)}{\mathrm{d}\theta} &= \int \lambda^\top
\frac{\partial f}{\partial \theta}\\ \mathrm{d}t + \lambda(t_0)^\top
\frac{\partial x_0}{\partial \theta} + \sum_j \frac{\partial
\ell_j}{\partial \theta} . \end{aligned} \tag{5}\\

cppDE uses the *discrete adjoint*, the reverse mode applied to the
integrator steps instead of the ODE. It yields the exact derivative of
the computed objective. The value pass, the forward solve that computes
the objective value, is performed without sensitivities and stores a
checkpoint at the start of every accepted step. From these checkpoints,
the sweep applies the transposed steps in reverse order ([reverse
mode](https://dmodverse.github.io/cppDE/articles/methods-reverse.html)).
The cost is a small multiple of the cost of the value pass and
independent of \\n\_\theta\\. In
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md), the
sweep is propagated through the Jacobian of the root ([Steady
states](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#derivatives-of-the-root)).

### Accuracy of a reverse gradient

By default the adjoint follows the step grid of the states without error
control.

| option of `optionsReverse` | effect |
|----|----|
| `refine = TRUE` | every step is subject to the CVODES backward error test under the solve tolerances; a failing step is repeated in substeps |
| `gradtol` | absolute tolerance for the contribution of each step to the gradient, which is then included in that test |

A trust region converges with a gradient whose error is small relative
to the gradient [\[1\]](#ref-carter1991global),
[\[2\]](#ref-nocedal2006numerical). `gradtol` bounds the error of every
step in absolute terms, and the errors of the steps add up over the
sweep; near the optimum, where the gradient vanishes, a fixed `gradtol`
does not ensure a small relative error ([checking the
sweep](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html)).

A refined sweep differentiates the trajectory with substeps instead of
the computed trajectory. In reverse mode, the first-order change between
the two is therefore added to the objective value, so that value and
gradient correspond to the same function; a value-only call also
performs the sweep. The change is computed from the seed, the vector in
the observed values from which the sweep starts ([value
correction](https://dmodverse.github.io/cppDE/articles/methods-reverse-checks.html#value-correction)).

## Forward over reverse

Forward over reverse applies forward tangents, one per parameter, to the
backward sweep, which returns one Hessian column per tangent. The cost
scales as that of a forward solve; the \\n\_\theta^2\\ Hessian entries
are accumulated, but no \\n_x n\_\theta^2\\ second-order sensitivities
are integrated or stored ([forward over
reverse](https://dmodverse.github.io/cppDE/articles/methods-forward-reverse.html)).

### Second derivatives along directions

FOCEI ([Nonlinear mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md))
requires second derivatives along the \\K\\ random-effect directions
only. Random effects of different groups never share a condition. The
\\k\\-th random effects of all groups therefore share one tangent
\\v_k\\, and one forward pass along \\K\\ tangents is sufficient for all
groups. A backward sweep with seed \\w\\ on the predictions and sigmas
of the data rows, and \\\dot w_k\\ along tangent \\k\\, returns \\J^\top
w\\ and

\\\sum_r w_r\\ \nabla^2 z_r\\ v_k + J^\top \dot w_k \tag{6}\\

for every \\k\\, where \\z_r\\ is the prediction or sigma of row \\r\\
and \\J\\ the Jacobian of these quantities. With the gradient of the row
loss as seed and \\L_r J_r v_k\\ as tangent derivative, \\L_r\\ the
Hessian (4), the sweep yields the second derivatives
\\\Phi_i^{\eta\eta}\\ and \\\Phi_i^{\eta\psi}\\ of the group objective
\\\Phi_i\\ in \\\eta\\ and in \\\eta\\, \\\psi\\, and the mode shift

\\\frac{\mathrm{d}\hat\eta}{\mathrm{d}\psi} = -(\Phi_i^{\eta\eta})^{-1}
\Phi_i^{\eta\psi} . \tag{7}\\

The gradients of the traces \\\operatorname{tr}(M\\ H_i)\\ in the volume
term require \\K\\ further seeds in the same sweep, for any number of
matrices \\M\\. Every cotangent, the derivative of the output propagated
back to an intermediate quantity, has \\K + 1\\ blocks, the seed and the
derivative of the seed along each tangent.

Reference:
[`odemodel()`](https://dmodverse.github.io/dMod2/reference/odemodel.md),
[`Xs()`](https://dmodverse.github.io/dMod2/reference/Xs.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md),
[`P()`](https://dmodverse.github.io/dMod2/reference/P.md),
[`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md),
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md)

## References

\[1\]

R. G. Carter, “On the global convergence of trust region algorithms
using inexact gradient information,” *SIAM Journal on Numerical
Analysis*, vol. 28, no. 1, pp. 251–265, 1991, doi:
[10.1137/0728014](https://doi.org/10.1137/0728014).

\[2\]

J. Nocedal and S. J. Wright, *Numerical optimization*, 2nd ed. in
Springer series in operations research and financial engineering. New
York: Springer, 2006. doi:
[10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5).
