# Marginal likelihood of mixed-effects models

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) maximizes
the marginal likelihood of nonlinear mixed-effects models. Guide:
[Nonlinear mixed-effects
models](https://dmodverse.github.io/dMod2/articles/guide-nlme.md).

## Marginal likelihood

A group is the unit that shares one draw of the random effects, for
example a subject or a gel, and comprises one or several conditions.
Group \\i\\ of \\G\\ has random effects \\\eta_i \in \mathbb{R}^K\\, the
unobserved deviations of the group from the population, which are
integrated out of the likelihood. With the inner parameters \\\phi_i =
h(\theta, \eta_i)\\, the observation model is

\\\begin{aligned} y\_{ij} &= g\bigl(x(t\_{ij};\\ \phi_i)\bigr) +
\varepsilon\_{ij}, \\ \varepsilon\_{ij} &\sim \mathcal{N}\bigl(0,
\sigma^2(\phi_i, t\_{ij})\bigr), \qquad \eta_i \sim \mathcal{N}(0,
\Omega), \end{aligned} \tag{1}\\

with \\\Omega\\ the covariance matrix of the random effects. The
population parameters \\\psi = (\theta, \Omega, \sigma)\\ are the
parameters estimated by
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md). The
structural parameters \\\theta\\ are those that are neither random
effects nor parameters of \\\Omega\\ or the error model; they include
the fixed effects. The log marginal likelihood is

\\\begin{aligned} \log L(\psi) &= \sum\_{i=1}^G \log L_i(\psi), \\
L_i(\psi) &= \int p(y_i \mid \eta_i, \psi)\\ p(\eta_i \mid \Omega)\\
\mathrm{d}\eta_i . \end{aligned} \tag{2}\\

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) minimizes
and reports \\-2 \log L\\; differences between nested fits are
likelihood-ratio statistics. The integrand is specified by
`normL2(data, g * x * p, errmodel = e)`, with sensitivities in
\\\eta_i\\ by the chain rule, plus the prior \\\sum_i \eta_i^\top
\Omega^{-1} \eta_i + G \log \lvert \Omega \rvert\\ from
`randomEffects(p)`. Conditions without a group contribute their \\-2
\log L\\ unchanged. `normT(..., df = 4)` specifies Student-t residuals.

## EM algorithm

With the posterior \\q_i(\eta_i) = p(\eta_i \mid y_i, \psi^{(t)})\\, the
distribution of the random effects of a group given the data, Jensen’s
inequality yields [\[1\]](#ref-dempster1977maximum)

\\\log L_i(\psi) \ge \underbrace{\mathbb{E}\_{q_i}\bigl\[\log p(y_i,
\eta_i \mid \psi)\bigr\]}\_{Q_i(\psi \mid \psi^{(t)})} -
\mathbb{E}\_{q_i}\bigl\[\log q_i(\eta_i)\bigr\], \tag{3}\\

with equality at \\\psi = \psi^{(t)}\\. EM alternates between computing
\\Q = \sum_i Q_i\\ and maximizing it, so that \\\log L\\ never
decreases. ECM [\[2\]](#ref-meng1993maximum) splits the M-step into
conditional steps, each over a subset of the parameters with the others
fixed. In ECME [\[3\]](#ref-liu1994ecme), some of these steps are
performed on the likelihood itself: \\\Omega\\ is updated in closed form
from \\Q\\, the structural parameters by optimization of the likelihood.
In [Sparsity
priors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html#hyperparameters),
\\-2Q\\ is minimized instead. The posterior has no closed form and is
replaced as follows:

| method | posterior and expectation | M-step | reported \\-2 \log L\\ |
|----|----|----|----|
| `"focei"` | Gaussian at the mode | trust region, Laplace | Laplace |
| `"quadrature"` | adaptive sparse grid at the mode | trust region, frozen nodes | quadrature |
| `"laplaceEM"` | Laplace moments, nodes of degree 3 | ECME | quadrature |
| `"saem"` | Metropolis draws, averaged | closed form, Newton on the averaged score | quadrature |

## FOCEI

### Laplace approximation

The approximation is based on

\\\Phi_i(\eta) = -2 \log p(y_i \mid \eta, \psi) - 2 \log p(\eta \mid
\Omega) - K \log(2\pi),\\

where the constant of the normal density of the prior is omitted. The
conditional mode \\\hat\eta_i\\ minimizes \\\Phi_i\\ and thereby
maximizes the posterior; \\H_i\\ is the Gauss-Newton curvature of
\\\Phi_i\\ at \\\hat\eta_i\\. Laplace’s approximation of (2) is \\-2
\log L_i \approx \Phi_i(\hat\eta_i) + \log \lvert H_i/2 \rvert\\, where
the constant cancels against that of the Gaussian integral. FOCEI,
first-order conditional estimation with interaction, minimizes

\\F(\psi) = \sum_i \Bigl\[ \Phi_i(\hat\eta_i) + \log \lvert H_i/2 \rvert
\Bigr\] \tag{4}\\

plus the full \\-2 \log L\\ of the conditions without a group. \\\log
\lvert H_i/2 \rvert\\ is the volume term, the log determinant of the
curvature of the posterior. \\H_i\\ includes the derivatives of
\\\sigma\\ with respect to \\\eta\\, the interaction of FOCEI
[\[4\]](#ref-wang2007derivation),
[\[5\]](#ref-pinheiro1995approximations). Conditional standard errors of
the modes are the square roots of the diagonal of \\2 H_i^{-1}\\. The
error of the approximation can have either sign and is of order \\1 /
n_i\\ for \\n_i\\ data points in the group, with a factor that increases
with \\K\\.

### Bilevel optimization

The inner problem determines the modes \\\hat\eta_i(\psi)\\ by one trust
region per group; the outer problem minimizes \\F\\ over \\\psi\\ by a
[trust
region](https://dmodverse.github.io/dMod2/articles/methods-trust.md). At
the modes, \\\partial \Phi_i / \partial \eta = 0\\, so that the shift of
the modes does not contribute to the derivative of \\\Phi_i\\,

\\\nabla\_\psi F = \sum_i \frac{\partial \Phi_i}{\partial \psi}
\Big\|\_{\hat\eta_i} + \sum_i \frac{\mathrm{d} \log \lvert H_i
\rvert}{\mathrm{d}\psi} . \tag{5}\\

The model Hessian is the Gauss-Newton Schur complement \\\sum_i
\bigl\[\Phi_i^{\psi\psi} - \Phi_i^{\psi\eta} (\Phi_i^{\eta\eta})^{-1}
\Phi_i^{\eta\psi}\bigr\]\\, where superscripts denote second
derivatives, plus the curvature of the volume term. The argument
`sparse` of [`em()`](https://dmodverse.github.io/dMod2/reference/em.md)
determines whether it is stored as a sparse matrix.

### Volume term

The derivative of the volume term requires second-order sensitivities,
since \\H_i\\ contains first-order sensitivities and also depends on
\\\psi\\ through the mode,

\\\begin{aligned} \frac{\mathrm{d} \log \lvert H_i \rvert}{\mathrm{d}
\psi_k} &= \operatorname{tr}\Bigl(H_i^{-1} \frac{\partial H_i}{\partial
\psi_k}\Big\|\_\eta\Bigr) \\ &\quad + \sum_l
\operatorname{tr}\Bigl(H_i^{-1} \frac{\partial H_i}{\partial
\eta_l}\Bigr) \frac{\mathrm{d} \hat\eta_l}{\mathrm{d} \psi_k}, \\
\frac{\mathrm{d}\hat\eta}{\mathrm{d}\psi} &= -(\Phi_i^{\eta\eta})^{-1}
\Phi_i^{\eta\psi} . \end{aligned} \tag{6}\\

| `control` | volume term |
|----|----|
| `derivMode = "forward-reverse"` (default) | traces from one forward pass and a backward sweep ([Sensitivities](https://dmodverse.github.io/dMod2/articles/guide-sensitivities.md)); exact gradient, curvature by SR1 |
| `derivMode = "forward-forward"` | second-order sensitivities; exact gradient, curvature without third-order terms |
| `secondOrderCorrection = FALSE` | derivative omitted; biased estimates |

The reported Hessian omits the third-order terms, as stated by
[`summary()`](https://rdrr.io/r/base/summary.html). For \\\sigma\\
depending on \\\eta\\, quadrature yields more accurate standard errors
of \\\Omega\\.

## Adaptive sparse-grid quadrature

The Laplace approximation yields biased estimates of \\\Omega\\ for
skewed posteriors, for example for oral doses sampled near absorption.
The cubature

\\\int e^{-\Phi_i/2}\\ \mathrm{d}\eta \approx \sum_b W_b\\
e^{-\Phi_i(\eta_b)/2}\\

removes this error successively with increasing level. It combines the
nested one-dimensional Genz-Keister rules [\[6\]](#ref-genz1996fully) by
the Smolyak sparse grid [\[7\]](#ref-smolyak1963quadrature),
[\[8\]](#ref-heiss2008likelihood), a sum of tensor products with far
fewer nodes than the full tensor grid,

\\A(L, K) = \sum\_{\lvert \mathbf{i} \rvert \le L} \Delta^{i_1} \otimes
\cdots \otimes \Delta^{i_K}, \tag{7}\\

where \\\Delta^l\\ is the difference of the one-dimensional rules of
levels \\l\\ and \\l - 1\\. Level \\L\\, the bound on the sum \\\lvert
\mathbf{i} \rvert\\ of the one-dimensional levels, is exact for total
degree \\2(L - K) + 1\\ against the Gaussian. Level \\K\\ corresponds to
the single Laplace node; for \\K = 3\\, levels 3 to 7 comprise 1, 7, 19,
45 and 117 nodes.

The grid of a group is initialized at the FOCEI Gaussian
\\\mathcal{N}(\hat\eta_i, 2 H_i^{-1})\\ [\[9\]](#ref-clausen2009maximum)
and is recentered at the posterior mean and covariance computed from it
[\[10\]](#ref-naylor1982applications), at most `maxRecenter` times. A
skewed or curved posterior is thereby integrated where the probability
mass is located. The gradient of \\\log L_i\\ is the quadrature of the
gradient at the nodes (Fisher’s identity). The Hessian is computed by
Louis’ identity. It is exact where the model is built with
`"forward-forward"` or `c("reverse", "forward-reverse")`; otherwise,
Gauss-Newton Hessians of the data term are used.

`method = "quadrature"` is initialized at the converged FOCEI fit and
iterates the following steps:

- **Rebuild.** The grids are constructed at the current \\\psi\\ with
  dimension-adaptive refinement [\[11\]](#ref-gerstner2003dimension):
  multi-indices \\\mathbf{i}\\ are added to a group in the directions in
  which \\e^{-\Phi_i/2}\\ deviates from the Gaussian, until the
  estimated error of \\-2 \log L_i\\ is below `tol` divided by the
  number of groups. A group that reaches `maxNodes` before is reported
  as capped.
- **Step.** A trust region over all parameters is applied on frozen
  nodes: nodes and weights are fixed while \\\psi\\ varies within the
  step, so that the quadrature is a smooth function of \\\psi\\.
- **Stop.** The iteration terminates when the Newton decrement, the
  decrease of \\-2 \log L\\ predicted by the quadratic model for a
  Newton step on the rebuilt nodes, is below `tolDecrement`, or when the
  step is below the resolution of the nodes.

Fixed effects are the coefficients of an effect formula, the same for
all groups. They are mu-referenced where the formula specifies \\\phi_i
= D_i \beta + \eta_i\\, with \\D_i\\ the design row of the group. A
shift of \\\beta\\ is then equivalent to a shift of \\\eta_i\\, and
mu-referenced fixed effects require no sensitivities of their own.

As a certificate at the estimate, every \\\log L_i\\ is estimated
independently by importance sampling. A group is flagged where the two
estimates differ by more than the errors of both, or where the Pareto
shape \\\hat k\\ [\[12\]](#ref-vehtari2024pareto), the shape of a
generalized Pareto distribution fitted to the largest importance
weights, exceeds 0.7: the tail of the weights is then so heavy that the
importance-sampling estimate is unreliable.

## Laplace EM

`method = "laplaceEM"` performs ECME. The structural parameters are
updated by trust-region steps on the likelihood over frozen nodes of
level \\K + 1\\. Every block of \\\Omega\\, the random effects of one ID
with full covariance and independent of the other blocks, is computed
from \\S = G^{-1} \sum_i M_i\\ with the posterior second moments \\M_i =
\hat\eta_i \hat\eta_i^\top + 2 H_i^{-1}\\; the modes alone would
underestimate \\\Omega\\. The fit terminates when the parameter change
and the extrapolated remaining distance are below `epsECM`.

## SAEM

`method = "saem"` is based on posterior draws and makes no Gaussian
assumption. It is suited to many random effects and to skewed,
heavy-tailed or multimodal posteriors [\[13\]](#ref-kuhn2004coupling).
Stochastic-approximation EM (SAEM) [\[14\]](#ref-delyon1999convergence)
averages the sufficient statistics by a Robbins-Monro recursion
[\[15\]](#ref-robbins1951stochastic),

\\\begin{aligned} s_k &= s\_{k-1} + \gamma_k \bigl( S(y, \eta^{(k)}) -
s\_{k-1} \bigr), \\ \eta^{(k)} &\sim q(\cdot \mid \psi^{(k-1)}), \qquad
\psi^{(k)} = \hat\psi(s_k), \end{aligned} \tag{8}\\

converging to a stationary point of \\\log L\\
[\[13\]](#ref-kuhn2004coupling), [\[14\]](#ref-delyon1999convergence).
\\\Omega\\ is computed from \\\sum_i \eta_i \eta_i^\top\\, mu-referenced
fixed effects by generalized least squares. The other structural
parameters are computed by a Newton step on an average of quadratic
models at the draws. This step vanishes at the zeros of the marginal
score, the gradient of \\\log L(\psi)\\.

| phase | rule |
|----|----|
| draws, in every phase | random-walk Metropolis steps and independence proposals from a multivariate Cauchy distribution at the mode, whose tails enable a chain to leave a secondary mode |
| burn-in | \\\gamma_k = 1\\, until no parameter drifts over `window` iterations, or `nBurnin` |
| averaging | \\\gamma_k = k^{-0.7}\\ over `2 * window` iterations, mean \\\bar\psi\\ of the later iterates [\[16\]](#ref-kushner2003stochastic) |
| score | draws at fixed \\\bar\psi\\, Newton steps (9) |

In the score phase the mean \\\bar s\\ of the complete-data score over
the draws estimates the marginal score at \\\bar\psi\\ (Fisher’s
identity). With the observed information \\I\_{\mathrm{obs}}\\, half the
Hessian of \\-2 \log L\\ from the adaptive quadrature,

\\\hat\psi = \bar\psi + I\_{\mathrm{obs}}^{-1} \bar s, \qquad \Delta =
\bar s^\top I\_{\mathrm{obs}}^{-1} \bar s, \qquad g =
\operatorname{tr}\bigl( I\_{\mathrm{obs}}^{-1} \operatorname{Cov}(\bar
s) \bigr) . \tag{9}\\

\\\Delta\\ is the predicted decrease of \\-2 \log L\\ and \\g\\ the
expected increase due to the Monte Carlo error;
\\\operatorname{Cov}(\bar s)\\ accounts for the autocorrelation of the
draws [\[17\]](#ref-geyer1992practical). If \\\Delta\\ exceeds the Monte
Carlo error, \\\bar\psi\\ is replaced by \\\hat\psi\\ and the draws are
restarted. The fit has converged when \\g\\ is below `mcTol`, \\\Delta\\
is below \\4 \cdot\\ `mcTol`, the draws span 50 autocorrelation times
and \\I\_{\mathrm{obs}}\\ is positive definite.

SAEM does not compute \\\log L\\. The reported value is determined by
adaptive quadrature at the estimate; \\I\_{\mathrm{obs}}\\ and the
standard errors are computed on grids with one tenth of
`quadrature$tol`.

### Nested groupings

With occasions \\j\\ within subjects \\i\\, \\\phi\_{ij} = D_i \beta +
\eta_i + \kappa\_{ij}\\, the integral (2) extends for each subject over
\\(\kappa\_{i1}, \dots, \kappa\_{iJ_i}, \eta_i)\\, with \\J_i\\ the
number of occasions. The data of an occasion depend on \\(\kappa\_{ij},
\eta_i)\\ alone, so that the occasions are conditionally independent
given \\\eta_i\\.

- **Quadrature.** Nodes that agree in \\(\kappa\_{ij}, \eta_i)\\ share
  the ODE solution of the occasion. The standard errors are computed on
  grids of at least level \\K + 2\\, exact for the fourth moments of a
  Gaussian posterior.
- **SAEM.** The random-walk steps are applied to the groupings in turn.
  Where both act on the same parameter, the shift \\\eta_i + \delta_i\\,
  \\\kappa\_{ij} - \delta_i\\ leaves the prediction unchanged, and
  \\\delta_i\\ is drawn from the normal conditional distribution without
  an ODE solution.

\\\Omega\\ of each grouping is computed from the second moments of the
groups of this grouping. Crossed groupings connect many groups to one
component and are fitted by FOCEI.

### Spike-and-slab random effects

A spike-and-slab random effect \\\eta\_{ij} = z\_{ij} v\_{ij}\\ of group
\\i\\ is 0 (spike) or normally distributed (slab) according to an
indicator \\z\_{ij}\\ with \\\Pr(z\_{ij} = 1) = p\\ and a slab value
\\v\_{ij} \sim \mathcal{N}(0, \tau^2)\\
[\[18\]](#ref-mitchell1988bayesian), [\[19\]](#ref-george1993variable).
In SAEM, two steps are added per iteration:

- **Collapsed indicator moves.** Each indicator is drawn from the
  conditional inclusion probability, \\\Pr(z\_{ij} = 1)\\ given the
  data, with the slab value integrated out
  [\[20\]](#ref-liu1994collapsed),

  \\\hat\pi\_{ij} = \frac{I}{I + f_0}, \qquad I = \int f(x)\\
  \mathrm{d}x , \tag{10}\\

  where \\f(x)\\ is the joint density of data and prior along the slab
  value \\x\\ and \\f_0\\ the same density at \\z\_{ij} = 0\\. \\I\\ is
  computed as a Gauss-Hermite sum. The draw is the proposal of an
  independence Metropolis-Hastings step
  [\[21\]](#ref-tierney1994markov), so that the sampled posterior is
  exact irrespective of the error of the sum. The slab values are then
  updated by random-walk steps.

- **Hyperparameters.** \\p\\ and \\\tau\\ are computed from averages of
  \\\sum \hat\pi\_{ij}\\ and \\\sum \hat\pi\_{ij}\\\mathbb{E}(x^2 \mid
  z\_{ij} = 1)\\, the Rao-Blackwellized statistics
  [\[22\]](#ref-casella1996rao): conditional expectations in place of
  the drawn indicators, with the same mean and smaller variance.

The reported \\p_0\\ is one minus the mean of \\\hat\pi\_{ij}\\; an
effect is selected where \\p_0\\ is below 1/2. \\-2 \log L\\ at the
estimate is that of `method = "focei"`.

Dirichlet-process random effects cluster the groups: the groups of a
cluster share one value, 0 for the population cluster and a normal draw
for each other cluster ([Sparsity
priors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.md)).

## Zero variance components

A variance that is not supported by the data converges to 0, minus
infinity on the log scale. For models with one grouping and several
blocks, a normal random effect that is alone in a block and has an
estimated standard deviation below 0.1 is therefore refitted at 0. If
\\-2 \log L\\ increases by at most `control$boundary`, the refit is
returned and the variance is named in `boundary`.

## References

\[1\]

A. P. Dempster, N. M. Laird, and D. B. Rubin, “Maximum likelihood from
incomplete data via the EM algorithm,” *Journal of the Royal Statistical
Society: Series B*, vol. 39, no. 1, pp. 1–38, 1977, doi:
[10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x).

\[2\]

X.-L. Meng and D. B. Rubin, “Maximum likelihood estimation via the ECM
algorithm: A general framework,” *Biometrika*, vol. 80, no. 2, pp.
267–278, 1993, doi:
[10.1093/biomet/80.2.267](https://doi.org/10.1093/biomet/80.2.267).

\[3\]

C. Liu and D. B. Rubin, “The ECME algorithm: A simple extension of EM
and ECM with faster monotone convergence,” *Biometrika*, vol. 81, no. 4,
pp. 633–648, 1994, doi:
[10.1093/biomet/81.4.633](https://doi.org/10.1093/biomet/81.4.633).

\[4\]

Y. Wang, “Derivation of various NONMEM estimation methods,” *Journal of
Pharmacokinetics and Pharmacodynamics*, vol. 34, no. 5, pp. 575–593,
2007, doi:
[10.1007/s10928-007-9060-6](https://doi.org/10.1007/s10928-007-9060-6).

\[5\]

J. C. Pinheiro and D. M. Bates, “Approximations to the log-likelihood
function in the nonlinear mixed-effects model,” *Journal of
Computational and Graphical Statistics*, vol. 4, no. 1, pp. 12–35, 1995,
doi:
[10.1080/10618600.1995.10474663](https://doi.org/10.1080/10618600.1995.10474663).

\[6\]

A. Genz and B. D. Keister, “Fully symmetric interpolatory rules for
multiple integrals over infinite regions with Gaussian weight,” *Journal
of Computational and Applied Mathematics*, vol. 71, no. 2, pp. 299–309,
1996, doi:
[10.1016/0377-0427(95)00232-4](https://doi.org/10.1016/0377-0427(95)00232-4).

\[7\]

S. A. Smolyak, “Quadrature and Interpolation Formulas for Tensor
Products of Certain Classes of Functions,” *Doklady Akademii Nauk SSSR*,
vol. 148, no. 5, pp. 1042–1045, 1963, Available:
<https://www.mathnet.ru/eng/dan27586>

\[8\]

F. Heiss and V. Winschel, “Likelihood approximation by numerical
integration on sparse grids,” *Journal of Econometrics*, vol. 144, no.
1, pp. 62–80, 2008, doi:
[10.1016/j.jeconom.2007.12.004](https://doi.org/10.1016/j.jeconom.2007.12.004).

\[9\]

W. H. O. Clausen, B. B. Rønn, and I. M. Skovgaard, “Maximum likelihood
estimation in nonlinear mixed effect models: Adaptive Gaussian
quadrature by sparse grid sampling,” in *Population approach group in
europe (PAGE) 18*, 2009, pp. Abstract 1584. Available:
<https://www.page-meeting.org/?abstract=1584>

\[10\]

J. C. Naylor and A. F. M. Smith, “Applications of a method for the
efficient computation of posterior distributions,” *Journal of the Royal
Statistical Society. Series C (Applied Statistics)*, vol. 31, no. 3, pp.
214–225, 1982, doi: [10.2307/2347995](https://doi.org/10.2307/2347995).

\[11\]

T. Gerstner and M. Griebel, “Dimension-adaptive tensor-product
quadrature,” *Computing*, vol. 71, no. 1, pp. 65–87, 2003, doi:
[10.1007/s00607-003-0015-5](https://doi.org/10.1007/s00607-003-0015-5).

\[12\]

A. Vehtari, D. Simpson, A. Gelman, Y. Yao, and J. Gabry, “Pareto
smoothed importance sampling,” *Journal of Machine Learning Research*,
vol. 25, no. 72, pp. 1–58, 2024, Available:
<https://jmlr.org/papers/v25/19-556.html>

\[13\]

E. Kuhn and M. Lavielle, “Coupling a stochastic approximation version of
EM with an MCMC procedure,” *ESAIM: Probability and Statistics*, vol. 8,
pp. 115–131, 2004, doi:
[10.1051/ps:2004007](https://doi.org/10.1051/ps:2004007).

\[14\]

B. Delyon, M. Lavielle, and E. Moulines, “Convergence of a stochastic
approximation version of the EM algorithm,” *The Annals of Statistics*,
vol. 27, no. 1, pp. 94–128, 1999, doi:
[10.1214/aos/1018031103](https://doi.org/10.1214/aos/1018031103).

\[15\]

H. Robbins and S. Monro, “A stochastic approximation method,” *The
Annals of Mathematical Statistics*, vol. 22, no. 3, pp. 400–407, 1951,
doi: [10.1214/aoms/1177729586](https://doi.org/10.1214/aoms/1177729586).

\[16\]

H. J. Kushner and G. G. Yin, *Stochastic approximation and recursive
algorithms and applications*, 2nd ed., vol. 35. in Stochastic modelling
and applied probability, vol. 35. New York: Springer, 2003. doi:
[10.1007/b97441](https://doi.org/10.1007/b97441).

\[17\]

C. J. Geyer, “Practical Markov chain Monte Carlo,” *Statistical
Science*, vol. 7, no. 4, pp. 473–483, 1992, doi:
[10.1214/ss/1177011137](https://doi.org/10.1214/ss/1177011137).

\[18\]

T. J. Mitchell and J. J. Beauchamp, “Bayesian variable selection in
linear regression,” *Journal of the American Statistical Association*,
vol. 83, no. 404, pp. 1023–1032, 1988, doi:
[10.1080/01621459.1988.10478694](https://doi.org/10.1080/01621459.1988.10478694).

\[19\]

E. I. George and R. E. McCulloch, “Variable selection via Gibbs
sampling,” *Journal of the American Statistical Association*, vol. 88,
no. 423, pp. 881–889, 1993, doi:
[10.1080/01621459.1993.10476353](https://doi.org/10.1080/01621459.1993.10476353).

\[20\]

J. S. Liu, “The collapsed Gibbs sampler in Bayesian computations with
applications to a gene regulation problem,” *Journal of the American
Statistical Association*, vol. 89, no. 427, pp. 958–966, 1994, doi:
[10.1080/01621459.1994.10476829](https://doi.org/10.1080/01621459.1994.10476829).

\[21\]

L. Tierney, “Markov chains for exploring posterior distributions,” *The
Annals of Statistics*, vol. 22, no. 4, pp. 1701–1728, 1994, doi:
[10.1214/aos/1176325750](https://doi.org/10.1214/aos/1176325750).

\[22\]

G. Casella and C. P. Robert, “Rao-Blackwellisation of sampling schemes,”
*Biometrika*, vol. 83, no. 1, pp. 81–94, 1996, doi:
[10.1093/biomet/83.1.81](https://doi.org/10.1093/biomet/83.1.81).
