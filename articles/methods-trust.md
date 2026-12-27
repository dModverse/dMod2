# Trust-region optimization

[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)
minimizes the objective function \\\ell(\theta)\\, \\-2 \log L\\ or \\-2
\log\\ of the posterior, by a trust-region method based on the exact
gradient [\[1\]](#ref-kaschek2019dmod). Arguments and usage are
described in
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.md).

## Trust-region method

At the iterate \\\theta_k\\ with the gradient \\b = \nabla
\ell(\theta_k)\\ and a symmetric matrix \\H\\, the exact Hessian or an
approximation such as Gauss-Newton or BFGS,
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md)
minimizes the quadratic model \\m(s)\\ of the change of \\\ell\\ along a
step \\s\\ inside the trust region, a ball of radius \\r\\,

\\\min\_{s} \\ m(s) = b^\top s + \tfrac{1}{2}\\ s^\top H s \quad
\text{subject to} \quad \lVert s \rVert \le r . \tag{1}\\

[Sources of the model Hessian](#sources-of-the-model-hessian) lists the
choices of \\H\\; all other components of the method are independent of
this choice.

### Trust-region subproblem

The subproblem (1) is solved exactly [\[2\]](#ref-more1983computing).
The solution satisfies \\(H + \nu I)\\ s = -b\\ with the multiplier
\\\nu \ge 0\\ of the radius constraint, where \\H + \nu I\\ is positive
semidefinite. With \\H = Q \Lambda Q^\top\\ and \\\gamma = Q^\top b\\,

\\s(\nu) = -Q (\Lambda + \nu I)^{-1} \gamma . \tag{2}\\

If \\H\\ is positive definite and the Newton step \\s(0)\\ lies inside
the region, it is the solution. Otherwise the step ends on the boundary,
and \\\nu\\ is the root of the secular equation

\\\phi(\nu) = \frac{1}{r} - \frac{1}{\lVert s(\nu) \rVert} = 0, \qquad
\nu \> \max(0, -\lambda\_{\min}) . \tag{3}\\

In the hard case, where \\b\\ has no component along the eigenvectors of
\\\lambda\_{\min} \< 0\\ and (3) has no root, a multiple of such an
eigenvector is added to extend the step to the boundary. Negative
curvature is thus followed to the boundary.

### Radius update

The ratio of actual to predicted decrease

\\\rho_k = \frac{\ell(\theta_k) - \ell(\theta_k + s_k)}{-m_k(s_k)}
\tag{4}\\

determines the acceptance of the step and the update of the radius, with
\\r\_{\max}\\ = `rmax`:

\\r\_{k+1} = \begin{cases} \min(r_k,\\ \lVert s_k \rVert) / 4, & \rho_k
\< 1/4, \\ \min(2 r_k,\\ r\_{\max}), & \rho_k \> 3/4 \text{ and } \lVert
s_k \rVert \ge 0.9\\ r_k, \\ r_k, & \text{otherwise.} \end{cases}
\tag{5}\\

A step with \\\rho_k \< 1/4\\ is rejected, as is a trial point where the
objective is not finite.

### Nonmonotone acceptance

With `stepControl$nonmonotone` \\= \eta \in (0, 1)\\, nonmonotone
acceptance replaces \\\ell(\theta_k)\\ in (4) by a weighted average
\\C_k\\ of past values [\[3\]](#ref-zhang2004nonmonotone), so an
accepted step may raise \\\ell\\:

\\Q\_{k+1} = \eta Q_k + 1, \qquad C\_{k+1} = \frac{\eta Q_k C_k +
\ell(\theta\_{k+1})}{Q\_{k+1}} . \tag{6}\\

The result is the best iterate visited.

### Bound constraints

`boundary = "reflective"` is the interior method of Coleman and Li
[\[4\]](#ref-coleman1994convergence). With \\v_i\\ the signed distance
to the bound in the descent direction \\-b_i\\ (1 if infinite), \\D =
\operatorname{diag}(\lvert v \rvert^{1/2})\\ and \\J^v\\ the diagonal of
\\\partial \lvert v \rvert / \partial \theta\\, the subproblem is solved
in scaled variables with

\\\hat b = D b, \qquad \hat B = D H D + \operatorname{diag}(b)\\ J^v .
\tag{7}\\

`gtol` tests \\\max_i \lvert v_i b_i \rvert\\, which vanishes at
interior stationary points and at active bounds. A step that leaves the
box is truncated, reflected or replaced by scaled steepest descent,
depending on which alternative yields the largest decrease predicted by
the model. `boundary = "clip"` removes active parameters from the
subproblem and clips the step.

### Termination criteria

The tests are listed in
[Optimization](https://dmodverse.github.io/dMod2/articles/guide-optimization.html#termination-criteria).
Termination on the gradient, the value or the model additionally
requires that the full Newton step predicts a decrease of at most
`mtol`,

\\\tfrac{1}{2}\\ \hat b^\top \hat B^{+} \hat b = \frac{1}{2}
\sum\_{\hat\lambda_i \> 0} \frac{(\hat q_i^\top \hat
b)^2}{\hat\lambda_i} \le \texttt{mtol} , \tag{8}\\

with \\\hat B^{+}\\ the inverse of \\\hat B\\ on the eigenvectors \\\hat
q_i\\ of positive eigenvalues \\\hat\lambda_i\\. Along a flat direction
a small gradient does not imply a value close to the minimum; (8) bounds
the difference. Stagnation, defined as five consecutive rejected steps
whose trial values differ from the current value by less than `ftol`,
terminates the run. The run is considered converged only if (8) is
satisfied with negative eigenvalues included by their absolute value.

An ODE solution of relative tolerance \\\epsilon\\ results in an error
of the value of approximately \\2 \epsilon \sum_j \lvert r_j g_j \rvert
/ \sigma_j\\, with the weighted residuals \\r_j\\ of the predictions
\\g_j\\. `ftol` and `gtol` should be set at or above this noise floor.

## Sources of the model Hessian

### Gauss-Newton approximation

The Hessian of \\\sum_j r_j^2\\ is \\2 J^\top J\\ plus a term with the
second derivatives of the residuals. Gauss-Newton retains the first
term, which is computed together with the gradient from the forward
sensitivities ([Sensitivities and
Hessians](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.html#gradient-and-hessian-of-the-objective)).
The second term is small where the residuals scatter around zero; with
large residuals the Gauss-Newton steps converge only linearly or
terminate before the minimum is reached.

### Exact Hessian

`hessianMethod = "exact"` computes the Hessian from second-order
sensitivities. It is exact also for large residuals, at a much higher
cost per iteration.

### BFGS update

Quasi-Newton updates construct an approximation \\B \approx \nabla^2
\ell\\ from the secant pair

\\s_k = \theta\_{k+1} - \theta_k, \qquad y_k = \nabla
\ell(\theta\_{k+1}) - \nabla \ell(\theta_k), \tag{9}\\

such that \\B\_{k+1} s_k = y_k\\. BFGS preserves the positive
definiteness of \\B\\, which requires \\s^\top y \> 0\\; the pair is
therefore damped [\[5\]](#ref-powell1978fast):

\\\tilde y = \vartheta y + (1 - \vartheta) B s, \qquad \vartheta =
\begin{cases} 1, & s^\top y \ge 0.2\\ s^\top B s, \\ \dfrac{0.8\\ s^\top
B s}{s^\top B s - s^\top y}, & \text{otherwise,} \end{cases} \tag{10}\\

\\B\_{k+1} = B_k - \frac{B_k s\\ s^\top B_k}{s^\top B_k s} +
\frac{\tilde y\\ \tilde y^\top}{s^\top \tilde y}. \tag{11}\\

The cautious test `qnCautious` omits pairs with \\s^\top y \le c \lVert
s \rVert \lVert y \rVert\\.

### SR1 update

SR1 satisfies the secant equation without definiteness and follows
negative curvature. With \\w = y - B_k s\\,

\\B\_{k+1} = B_k + \frac{w\\ w^\top}{w^\top s}, \tag{12}\\

where the update is omitted if \\w^\top s\\ is close to zero. Rejected
trial points yield valid pairs as well
[\[6\]](#ref-nocedal2006numerical); `qnRejected` uses them.

### Structured secant updates

The structured secant updates retain the Gauss-Newton Hessian \\G\\ at
every iterate and approximate only the missing second term,

\\B_k = G_k + A_k . \tag{13}\\

For the residuals \\r\\ with Jacobian \\J\\ the correction \\A\\ is
based on the secant of Dennis, Martínez and Tapia
[\[7\]](#ref-dennis1989convergence), as in Fides
[\[8\]](#ref-froehlich2022fides):

\\y^\\\_k = 2\\ (J\_{k+1} - J_k)^\top r\_{k+1} . \tag{14}\\

Terms of constant Hessian, such as a Gaussian prior, do not contribute
to it. The first step is a Gauss-Newton step, \\A_0 = 0\\.

| `hessianMethod` | update of \\A\\ |
|----|----|
| `"sbfgs"` | \(11\) applied to \\G\_{k+1} + A_k\\ with the pair \\(s_k,\\ G\_{k+1} s_k + y^\\\_k)\\ |
| `"ssr1"` | \(12\) applied to \\A_k\\ with the pair \\(s_k,\\ y^\\\_k)\\ |
| `"gnsbfgs"` | hybrid of Zhou and Chen [\[9\]](#ref-zhou2010global): (11) applied to \\A_k\\ where \\s_k^\top y^\\\_k \ge \epsilon \lVert s_k \rVert^2\\, plain Gauss-Newton elsewhere |
| `"gnssr1"` | the same hybrid with (12) and \\\lvert s_k^\top y^\\\_k \rvert\\ in the test |

`qnScaling = "residual"`, always enabled for the hybrids, scales the
correction by the residual norm [\[10\]](#ref-yabe1998quadratic), \\B_k
= G_k + \lVert r_k \rVert A_k\\. The correction then vanishes for an
exact fit of the data, a zero residual, where Gauss-Newton converges
quadratically.

### Seed and memory

The seed is the initial matrix of the BFGS update. A seed that is wrong
by orders of magnitude is corrected only slowly. This occurs in sloppy
models, whose Hessian eigenvalues are distributed evenly over many
orders of magnitude [\[11\]](#ref-gutenkunst2007universally). With
`qnMemory` \\= m \> 0\\ the approximation is rebuilt from \\\gamma I\\,
\\\gamma = y^\top y / s^\top y\\ [\[12\]](#ref-shanno1978matrix), and
the last \\m\\ pairs, as in L-BFGS.

### Hessian phases

A run can consist of phases, each with one source of \\H\\. A phase
hands over to the next where a termination criterion or the `iterlim` of
the phase would end the run, or, with `radiusStall` \\= n\\, after \\n\\
consecutive iterations with unchanged radius.

The default of
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md) is the
hybrid method of Fides [\[8\]](#ref-froehlich2022fides): Gauss-Newton,
then BFGS once the radius has remained unchanged for 20 iterations. This
occurs where the residuals at the minimum are large and Gauss-Newton
converges linearly. The BFGS matrix is updated along the whole path and
has therefore accumulated curvature information by then.

### Sparse Hessians

A Hessian \\H = S + U D U^\top\\, \\S\\ sparse and the low-rank part \\U
D U^\top\\ of few columns, yields the same steps without the
eigendecomposition: in every iterate of (3), \\S + \nu I\\ is factorized
by sparse Cholesky decomposition and \\U D U^\top\\ is included by the
Woodbury identity. `sparse = "auto"` selects the path by comparing the
cost of a step on both. A BFGS phase on the sparse path retains the last
\\m\\ pairs in the compact representation of L-BFGS
[\[13\]](#ref-byrd1994representations), as a further low-rank part.

## L1 penalties

[`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md)
minimizes the objective plus an L1 penalty on the parameters \\P\\
[\[14\]](#ref-tibshirani1996regression),

\\\ell(\theta) + \sum\_{i \in P} \lambda_i \lvert \theta_i - \mu_i
\rvert , \tag{15}\\

with references \\\mu_i\\ and strengths \\\lambda_i\\. A parameter at
the kink \\\theta_i = \mu_i\\ remains there as long as \\\lvert \partial
\ell / \partial \theta_i \rvert \le \lambda_i\\, and a step across the
kink is truncated to \\\mu_i\\, so zero differences are exact. Variants:

- one-sided: \\\lambda_i \max(0,\\ \mu_i - \theta_i)\\
- gate: \\\lambda_i (\theta_i - \mu_i)\\ with \\\theta_i \ge \mu_i\\
- fused block \\B\\, the clustered lasso
  [\[15\]](#ref-hauber2023uncovering): \\\lambda \sum\_{p \< q \in B}
  w\_{pq}\\ \lvert \theta_p - \theta_q \rvert\\, which merges the
  parameters of \\B\\ into clusters of equal value

## Comparison on the Oppelt model

The Oppelt model ([Model and
data](https://dmodverse.github.io/dMod2/articles/guide-model.md)) was
fitted from the same 100 prior draws with every source, with at most
1000 iterations and 30 minutes per task (`optimizers.R`).

|  | converged | hits | iterations | seconds per fit | seconds per hit |
|:---|---:|---:|---:|---:|---:|
| default (Fides hybrid) | 92 | 21 | 282 | 25 | 238 |
| Gauss-Newton | 84 | 21 | 280 | 25 | 222 |
| BFGS | 85 | 17 | 684 | 13 | 91 |
| SR1 | 48 | 15 | 912 | 17 | 111 |
| exact | 97 | 15 | 295 | 165 | 1247 |
| GN, then BFGS | 91 | 21 | 614 | 13 | 64 |
| SBFGS | 83 | 18 | 690 | 61 | 706 |
| SBFGS, scaled | 86 | 17 | 584 | 48 | 431 |
| SSR1 | 92 | 19 | 414 | 35 | 361 |
| SSR1, scaled | 95 | 25 | 355 | 30 | 161 |
| GNSBFGS | 88 | 20 | 205 | 18 | 154 |
| GNSSR1 | 88 | 21 | 431 | 39 | 212 |

The reported iterations and seconds are medians. A plateau is a group of
fits with one final value, a local optimum; a hit is a fit that ends
within 5 of the best value. The figure shows all 100 fits for six of the
sources. Fits more than 400 above the best value are drawn at the upper
edge, and 3 without a finite value are omitted:

![](methods-trust_files/figure-html/unnamed-chunk-3-1.png)

- The default converges more often than Gauss-Newton, at about the same
  time per hit.
- The exact Hessian converges most often, but one evaluation costs 5
  times the forward sensitivities of Gauss-Newton.
- A reverse gradient costs 1/8 of them. Twenty Gauss-Newton iterations
  followed by BFGS on the reverse gradient require the least time per
  hit.
- `"ssr1"` with residual scaling yields the most hits.

Reference:
[`trust()`](https://dmodverse.github.io/dMod2/reference/trust.md),
[`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md),
[`mstrust()`](https://dmodverse.github.io/dMod2/reference/mstrust.md),
[`msParframe()`](https://dmodverse.github.io/dMod2/reference/msParframe.md),
[`plotValues()`](https://dmodverse.github.io/dMod2/reference/plotValues.md)

## References

\[1\]

D. Kaschek, W. Mader, M. Fehling-Kaschek, M. Rosenblatt, and J. Timmer,
“Dynamic modeling, parameter estimation, and uncertainty analysis in R,”
*Journal of Statistical Software*, vol. 88, no. 10, pp. 1–32, 2019, doi:
[10.18637/jss.v088.i10](https://doi.org/10.18637/jss.v088.i10).

\[2\]

J. J. Moré and D. C. Sorensen, “Computing a trust region step,” *SIAM
Journal on Scientific and Statistical Computing*, vol. 4, no. 3, pp.
553–572, 1983, doi: [10.1137/0904038](https://doi.org/10.1137/0904038).

\[3\]

H. Zhang and W. W. Hager, “A nonmonotone line search technique and its
application to unconstrained optimization,” *SIAM Journal on
Optimization*, vol. 14, no. 4, pp. 1043–1056, 2004, doi:
[10.1137/S1052623403428208](https://doi.org/10.1137/S1052623403428208).

\[4\]

T. F. Coleman and Y. Li, “On the convergence of interior-reflective
Newton methods for nonlinear minimization subject to bounds,”
*Mathematical Programming*, vol. 67, no. 1–3, pp. 189–224, 1994, doi:
[10.1007/BF01582221](https://doi.org/10.1007/BF01582221).

\[5\]

M. J. D. Powell, “A fast algorithm for nonlinearly constrained
optimization calculations,” in *Numerical analysis*, vol. 630, G. A.
Watson, Ed., in Lecture notes in mathematics, vol. 630., Berlin,
Heidelberg: Springer, 1978, pp. 144–157. doi:
[10.1007/BFb0067703](https://doi.org/10.1007/BFb0067703).

\[6\]

J. Nocedal and S. J. Wright, *Numerical optimization*, 2nd ed. in
Springer series in operations research and financial engineering. New
York: Springer, 2006. doi:
[10.1007/978-0-387-40065-5](https://doi.org/10.1007/978-0-387-40065-5).

\[7\]

J. E. Dennis, H. J. Martínez, and R. A. Tapia, “Convergence theory for
the structured BFGS secant method with an application to nonlinear least
squares,” *Journal of Optimization Theory and Applications*, vol. 61,
no. 2, pp. 161–178, 1989, doi:
[10.1007/BF00962795](https://doi.org/10.1007/BF00962795).

\[8\]

F. Fröhlich and P. K. Sorger, “Fides: Reliable trust-region optimization
for parameter estimation of ODE models,” *PLOS Computational Biology*,
vol. 18, no. 7, p. e1010322, 2022, doi:
[10.1371/journal.pcbi.1010322](https://doi.org/10.1371/journal.pcbi.1010322).

\[9\]

W. Zhou and X. Chen, “Global convergence of a new hybrid Gauss-Newton
structured BFGS method for nonlinear least squares problems,” *SIAM
Journal on Optimization*, vol. 20, no. 5, pp. 2422–2441, 2010, doi:
[10.1137/090748470](https://doi.org/10.1137/090748470).

\[10\]

H. Yabe and H. Ogasawara, “Quadratic and superlinear convergence of the
Huschens method for nonlinear least squares problems,” *Computational
Optimization and Applications*, vol. 10, no. 1, pp. 79–103, 1998, doi:
[10.1023/A:1018391917880](https://doi.org/10.1023/A:1018391917880).

\[11\]

R. N. Gutenkunst, J. J. Waterfall, F. P. Casey, K. S. Brown, C. R.
Myers, and J. P. Sethna, “Universally sloppy parameter sensitivities in
systems biology models,” *PLOS Computational Biology*, vol. 3, no. 10,
p. e189, 2007, doi:
[10.1371/journal.pcbi.0030189](https://doi.org/10.1371/journal.pcbi.0030189).

\[12\]

D. F. Shanno and K.-H. Phua, “Matrix conditioning and nonlinear
optimization,” *Mathematical Programming*, vol. 14, no. 1, pp. 149–160,
1978, doi: [10.1007/BF01588962](https://doi.org/10.1007/BF01588962).

\[13\]

R. H. Byrd, J. Nocedal, and R. B. Schnabel, “Representations of
quasi-Newton matrices and their use in limited memory methods,”
*Mathematical Programming*, vol. 63, no. 1–3, pp. 129–156, 1994, doi:
[10.1007/BF01582063](https://doi.org/10.1007/BF01582063).

\[14\]

R. Tibshirani, “Regression shrinkage and selection via the lasso,”
*Journal of the Royal Statistical Society: Series B*, vol. 58, no. 1,
pp. 267–288, 1996, doi:
[10.1111/j.2517-6161.1996.tb02080.x](https://doi.org/10.1111/j.2517-6161.1996.tb02080.x).

\[15\]

A. L. Hauber, M. Rosenblatt, and J. Timmer, “Uncovering specific
mechanisms across cell types in dynamical models,” *PLOS Computational
Biology*, vol. 19, no. 9, p. e1010867, 2023, doi:
[10.1371/journal.pcbi.1010867](https://doi.org/10.1371/journal.pcbi.1010867).
