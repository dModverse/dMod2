# Sparsity priors

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) integrates
over random effects whose deviations are exactly zero unless the data
support them. Two distributions of `gr(group, dist = )` specify such
deviations:

- [`spikeSlab()`](https://dmodverse.github.io/dMod2/reference/normal.md)
  treats every deviation \\\eta_k\\ individually
  [\[1\]](#ref-mitchell1988bayesian), [\[2\]](#ref-george1993variable),

  \\p(\eta_k) = (1 - \rho)\\ \delta_c(\eta_k) + \rho\\
  \mathcal{N}(\eta_k;\\ \mu_0, \tau^2) . \tag{1}\\

  The spike fixes the deviation at a single value \\c\\; under the slab
  it is drawn from a normal distribution. The defaults are \\c = \mu_0 =
  0\\; other values are specified by `spike` and `mean` ([Spike at a
  given value](#spike-at-a-given-value)).

- [`dirichletProcess()`](https://dmodverse.github.io/dMod2/reference/normal.md)
  additionally clusters the groups: the groups of one cluster share one
  deviation, which is 0 for the cluster of the population value and
  otherwise one draw from \\\mathcal{N}(0, \tau^2)\\ ([Dirichlet-process
  random effects](#dirichlet-process-random-effects)).

The hyperparameters, \\\rho\\ and \\\tau\\ or the concentration
\\\alpha\\ and \\\tau\\, are estimated, fixed at given values, or
assigned a prior ([Hyperpriors](#hyperpriors)). Usage: [Sparse
deviations](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.md);
normal random effects: [Marginal likelihood of mixed-effects
models](https://dmodverse.github.io/dMod2/articles/methods-nlme.md).

## Selection of deviations

The selection of deviations is a selection among structures. A structure
is a subset of deviations in the slab, with \\2^K\\ subsets for \\K\\
candidates, or a partition of the groups into clusters.

| approach | selection | limits |
|----|----|----|
| likelihood-ratio tests | one coordinate at a time | the result depends on which others are free and on the test order |
| L1 penalty \\\lambda \sum \lvert \eta \rvert\\ [\[3\]](#ref-tibshirani1996regression), [`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md) | small deviations are 0 at a scanned \\\lambda\\ | shrinks every selected deviation, retains one of several deviations coupled by the data, yields no probability |
| spike and slab | every subset weighted by the marginal likelihood | relies on the approximation of the integral |
| clustered lasso [\[4\]](#ref-hauber2023uncovering), `fuse` of [`trustL1()`](https://dmodverse.github.io/dMod2/reference/trust.md) | groups with equal values at a scanned \\\lambda\\ | as the L1 penalty |
| Dirichlet process | every partition weighted by the marginal likelihood | as the spike and slab |

Under the spike and slab, candidates that the data cannot distinguish
share the posterior and have intermediate probabilities. Where the data
do not determine the fixed effects, the prior of the fixed effects
determines the selection among structures of equal fit. This ambiguity
is resolved only by a reduction of the model to the parameters
determined by the data.

## Approximate marginal

This section covers \\c = \mu_0 = 0\\ and the Dirichlet process with
estimated or given hyperparameters: the data term is expanded once per
group, and the sparse prior is integrated on that expansion. The other
cases require one integral per subset ([Spike at a given
value](#spike-at-a-given-value)).

### Joint mode

The mode of a group is the value of the random effects that maximizes
data likelihood times prior. \\D_i(\eta_i)\\ is the data \\-2 \log L\\
of group \\i\\. The random effects of a group split into normal
coordinates \\N\\ with covariance \\\Omega\\ and sparse ones \\S\\. The
joint mode \\\hat\eta\\ minimizes

\\\Phi(\eta) = \sum_i \Bigl\[ D_i(\eta_i) + \eta\_{iN}^\top \Omega^{-1}
\eta\_{iN} + \sum\_{k \in S} \frac{\eta\_{ik}^2}{\tau^2} \Bigr\] ,
\tag{2}\\

with the slab alone as prior of the sparse coordinates. The joint mode
is smooth in the parameters, so that the marginal does not jump where
the most probable structure changes.

### Expansion of the data term

At the mode the data term has the gradient \\\nabla D_i\\ and the
Gauss-Newton curvature \\H_i\\, with \\2 \Omega^{-1}\\ added to the
normal block \\H\_{NN}\\ as in [the Laplace
approximation](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#laplace-approximation).
Integration over the normal coordinates yields the term \\\exp(-\tfrac12
\eta\_{iS}^\top P_i\\ \eta\_{iS} + b_i^\top \eta\_{iS})\\ in the sparse
coordinates, up to a constant,

\\\tilde H_i = H\_{SS} - H\_{SN} H\_{NN}^{-1} H\_{NS}, \qquad P_i =
\tfrac12 \tilde H_i , \qquad b_i = \tfrac12 \bigl( \tilde H_i\\
\hat\eta\_{iS} - \nabla_S D_i \bigr) . \tag{3}\\

The marginal is

\\\begin{aligned} -2 \log L \approx {} & \sum_i \Bigl\[
D_i(\hat\eta_i) + \log \lvert H\_{NN}/2 \rvert + \tfrac12
\hat\eta\_{iS}^\top \tilde H_i\\ \hat\eta\_{iS} - \nabla_S D_i^\top
\hat\eta\_{iS} \\ & \qquad + \hat\eta\_{iN}^\top \Omega^{-1}
\hat\eta\_{iN} \Bigr\] + G \log \lvert \Omega \rvert - 2 \log I + D_0 ,
\end{aligned} \tag{4}\\

where \\G\\ is the number of groups, \\D_0\\ is the \\-2 \log L\\ of
conditions without random effects and of other terms such as priors, and

\\I = \int \prod_i \exp\Bigl( -\tfrac12\\ \eta\_{iS}^\top P_i\\
\eta\_{iS} + b_i^\top \eta\_{iS} \Bigr)\\ p(\eta_S)\\ d\eta_S \tag{5}\\

with the exact sparse prior \\p\\. Without sparse coordinates (4) is the
[FOCEI
value](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#focei).

### Spike and slab

For one group, the subset \\F\\ comprises the coordinates in the slab.
Every subset contributes a Gaussian integral,

\\I = \sum_F \rho^{\|F\|} (1 - \rho)^{K - \|F\|}\\ \frac{\lvert V_F
\rvert^{1/2}}{\tau^{\|F\|}}\\ \exp\bigl( \tfrac12 b_F^\top V_F\\ b_F
\bigr) , \qquad V_F = \bigl( P\_{FF} + \tau^{-2} \mathbb{1} \bigr)^{-1}
. \tag{6}\\

\\\Pr(F \mid y)\\ is the term of \\F\\ divided by \\I\\. Given \\F\\,
\\\eta_F \sim \mathcal{N}(V_F b_F, V_F)\\ and the remaining coordinates
are 0. The inclusion probability of coordinate \\k\\ is the posterior
probability of the slab,

\\1 - p\_{0k} = \sum\_{F \ni k} \Pr(F \mid y) , \tag{7}\\

and \\p\_{0k}\\ is reported as `p0`. For a single coordinate with \\\mu
= V b\\ it is

\\1 - p_0 = \operatorname{logit}^{-1} \Bigl( \operatorname{logit} \rho +
\frac{\mu^2}{2 V} + \tfrac12 \log \frac{V}{\tau^2} \Bigr) : \tag{8}\\

the terms are the prior log odds, the improvement of the fit, and a
penalty for the larger width of the slab compared to the posterior.

The sum (6) is computed exactly for up to \\2^{24}\\ terms, the
partition sum of the [Dirichlet process](#partition-sum) for up to 14
groups.

## Expectation consistent approximation

Where \\P_i\\ couples a Dirichlet-process effect with another sparse
one, or (6) has too many terms, \\I\\ is computed by the expectation
consistent (EC) approximation [\[5\]](#ref-opper2005expectation): the
intractable posterior is replaced by two tractable distributions with
equal means and variances. With \\\mathcal{G}(\eta) = \prod_i
\exp(-\tfrac12 \eta_i^\top P_i \eta_i + b_i^\top \eta_i)\\ and
\\\phi(\eta) = (\eta_k, -\eta_k^2/2)\_k\\:

- \\q \propto p\\ e^{\lambda^\top \phi}\\, the tilted distribution, has
  the exact prior and a diagonal Gaussian, the cavity \\\lambda\\, in
  place of the coupled data term;
- \\r \propto \mathcal{G}\\ e^{\gamma^\top \phi}\\ has the exact
  coupling and diagonal Gaussian factors, the sites \\\gamma\\, in place
  of the prior.

With \\A_q(\lambda) = \log \int p\\ e^{\lambda^\top \phi}\\,
\\A_r(\gamma) = \log \int \mathcal{G}\\ e^{\gamma^\top \phi}\\ and
\\A_s(\nu) = \log \int e^{\nu^\top \phi}\\,

\\\log I \\\approx\\ A_q(\lambda) + A_r(\gamma) - A_s(\nu), \qquad \nu =
\lambda + \gamma, \tag{9}\\

where \\q\\, \\r\\ and \\e^{\nu^\top \phi}\\ agree in mean and variance
of every coordinate. The value is exact without coupling and for
Gaussian factors; it is not a bound. A double-loop algorithm
[\[6\]](#ref-heskes2005approximate) solves for \\\lambda\\ and
\\\gamma\\ and converges for any coupling. `fit$coupling` is
`"expectationConsistent"` where a group required EC and `NULL`
otherwise.

## Hyperparameters

### Exact gradient

The derivatives of \\\log I\\ are posterior moments,

\\\frac{\partial \log I}{\partial b_i} = \mathbb{E}\\ \eta\_{iS}, \qquad
\frac{\partial \log I}{\partial P_i} = -\tfrac12\\ \mathbb{E}\\
\eta\_{iS} \eta\_{iS}^\top , \tag{10}\\

which under EC are the moments of \\r\\. A derivative in a
hyperparameter is the posterior expectation of the derivative of the log
prior. The chain rule through (3) requires the derivatives of \\\nabla
D_i\\ and \\H_i\\, computed from second derivatives of the model as for
[the FOCEI volume
term](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#volume-term),
and the shift of the mode with the parameters \\\psi\\,

\\\frac{\mathrm{d} \hat\eta}{\mathrm{d} \psi} = -\bigl( \nabla^2\_\eta
\Phi \bigr)^{-1} \nabla^2\_{\eta \psi} \Phi . \tag{11}\\

The gradient is exact for the approximate marginal (4).

### M-steps

In the [EM
algorithm](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#em-algorithm)
the complete data are \\\eta\\ and the indicators \\z\_{ik}\\ (1 slab, 0
spike). With \\n\\ the number of deviations of a term, the expected
number in the slab \\\bar n = \sum (1 - p\_{0,ik})\\ and the expected
sum of squares \\\mathbb{E} \sum v^2 = \sum \mathbb{E}\\ \eta\_{ik}^2\\,

\\-2Q(\rho, \tau) = -2 \bar n \log \rho - 2 (n - \bar n) \log (1 -
\rho) + 2 \bar n \log \tau + \frac{\mathbb{E} \sum v^2}{\tau^2} .
\tag{12}\\

The minimum defines the M-step,

\\\rho = \frac{\bar n}{n}, \qquad \tau^2 = \frac{\mathbb{E} \sum
v^2}{\bar n}, \qquad \bar n = \sum_k \sum\_{i=1}^{G}
\frac{\alpha}{\alpha + i} , \tag{13}\\

where the last equation is solved for the concentration \\\alpha\\ of
the Dirichlet process over the symbols \\k\\ of the term, with \\\bar
n\\ the expected number of clusters off the population value and \\v\\
the values of these clusters. EM alone converges slowly for a
hyperparameter estimated from few groups, since the error decreases per
iteration only by a factor equal to the fraction of missing information
[\[7\]](#ref-dempster1977maximum).

### Joint trust region

[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) updates the
fixed parameters and \\\log \tau\\, \\\log \alpha\\,
\\\operatorname{logit} \rho\\ jointly in one [trust
region](https://dmodverse.github.io/dMod2/articles/methods-trust.html#def-trust-region)
with the exact gradient. The model Hessian consists of

- for the fixed parameters, the Gauss-Newton or exact data Hessian after
  elimination of the random effects, with the sparse random effects at
  the curvature of the posterior;
- for a hyperparameter \\u\\ with M-step \\u^\*\\, the secant
  \\\partial_u (-2Q) / (u - u^\*)\\, positive since \\-2Q\\ is convex in
  \\u\\. For \\\rho\\ and \\\alpha\\, a Newton step with this secant is
  the M-step;
- a BFGS correction, which approximates the missing information and the
  cross curvature from the steps [\[8\]](#ref-lange1995quasi),
  [\[9\]](#ref-jamshidian1997acceleration).

Far from the optimum, a step is an EM step in the hyperparameters and a
Gauss-Newton step in the fixed parameters; near the optimum, convergence
is superlinear. The model Hessian is not the Hessian of the marginal,
and `fit$hessian` is therefore `NULL` ([Standard
errors](#standard-errors)).

## Reported structure

The fit reports the most probable structure, the subset or partition
with the largest posterior probability. Deviations at the spike are
exactly zero. `mode` of a slab deviation is the slab mean given that
structure, \\V\_{F} b\_{F}\\ in (6); a single coordinate or a coordinate
under EC is assigned to the slab where \\1 - p_0 \> \tfrac12\\. `se` is
the posterior standard deviation over spike and slab, not conditional on
the structure. The columns of `fit$random` are listed in [Sparse
deviations](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.html#reported-structure).

A random effect that does not enter any data of the group in the
symbolic model remains at 0 with the prior standard deviation and, for
the spike and slab, \\p_0 = 1 - \rho\\. It does not contribute to the
marginal or the hyperparameter updates.

## Standard errors

With spike-and-slab random effects the marginal is a sum over groups,
and the gradient decomposes into the group scores \\s_i = \nabla \log
L_i\\ with mean \\\bar s\\. The empirical information is

\\\mathcal{I} = \frac{G}{G - 1} \sum\_{i=1}^{G} (s_i - \bar s)(s_i -
\bar s)^\top + \tfrac12 H_0 , \tag{14}\\

where \\H_0\\ is the Hessian of \\D_0\\, priors included. The
information is stored in `fit$information` and inverted by
[`vcov()`](https://rdrr.io/r/stats/vcov.html). The first term has rank
at most \\G - 1\\, and \\H_0\\ must cover the remaining directions.
Otherwise, [`vcov()`](https://rdrr.io/r/stats/vcov.html) raises an error
and standard errors are `NA`. Under
[`dirichletProcess()`](https://dmodverse.github.io/dMod2/reference/normal.md)
the marginal is not a sum over groups, and the empirical information is
not available; confidence intervals are computed by
`confint(method = "profile")`.

## Dirichlet-process random effects

### Ewens prior

The groups and the population value, the anchor, form clusters. The
cluster of the anchor has deviation zero; every other cluster has a
common deviation drawn from \\\mathcal{N}(0, \tau^2)\\. The partitions
\\\mathcal{C}\\ of the \\G\\ groups and the anchor follow the Ewens
distribution [\[10\]](#ref-pitman2006combinatorial): starting from the
anchor, a group joins a cluster with probability proportional to the
cluster size, including the anchor, or forms a new cluster with
probability proportional to \\\alpha\\,

\\\Pr(\mathcal{C}) = \frac{\alpha^{\lvert \mathcal{C} \rvert - 1}
\prod\_{T \in \mathcal{C}} (\lvert T \rvert - 1)!} {\prod\_{i=1}^{G}
(\alpha + i)} , \tag{15}\\

where \\\lvert \mathcal{C} \rvert\\ is the number of clusters and
\\\lvert T \rvert\\ are the cluster sizes. For \\\alpha \to 0\\ every
group is at the population value, for \\\alpha \to \infty\\ every group
forms a separate cluster; the expected number of clusters off the
population value is \\\sum\_{i=1}^{G} \alpha / (\alpha + i)\\.

### Partition sum

For the factors \\\exp(-\tfrac12 a_i \eta^2 + b_i \eta)\\ of one symbol
in (5), a cluster \\T\\ with \\A_T = \sum\_{i \in T} a_i\\ and \\B_T =
\sum\_{i \in T} b_i\\ has the weight

\\w(T) = \begin{cases} (\lvert T \rvert - 1)! & \text{with the anchor,}
\\ \alpha\\ (\lvert T \rvert - 1)!\\ \bigl(1 + \tau^2 A_T\bigr)^{-1/2}
\exp\Bigl( \dfrac{B_T^2}{2 (A_T + \tau^{-2})} \Bigr) & \text{else.}
\end{cases} \tag{16}\\

With \\\mathcal{Z}(X)\\ the sum over the partitions of \\X\\ of the
products of cluster weights and \\U\\ the groups with the anchor,

\\\mathcal{Z}(X) = \sum\_{T \subseteq X,\\ \min X \in T} w(T)\\
\mathcal{Z}(X \setminus T), \qquad I =
\frac{\mathcal{Z}(U)}{\prod\_{i=1}^{G} (\alpha + i)} , \tag{17}\\

with \\3^{G+1}\\ terms, computed exactly for up to 14 groups. The
probabilities of the clusters follow from the same recursion, and the
most probable partition is obtained with the maximum in place of the
sum.

### SAEM

For more groups, `method = "saem"` samples the partition, as in
[SAEM](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#saem)
for normal random effects. In each iteration, one Gibbs sweep per
symbol, algorithm 8 of Neal [\[11\]](#ref-neal2000markov), assigns each
group to a cluster. An existing cluster is selected with probability
proportional to the cluster size times the likelihood at the cluster
value, a new cluster, with a value drawn from the slab, with probability
proportional to \\\alpha\\ times the likelihood. The cluster values and
the normal random effects are updated by Metropolis steps, \\\tau\\ and
\\\alpha\\ by (13) with averages over the draws. The fit reports the
most frequent partition of the late draws and, as \\p_0\\, the fraction
of draws at the population value.

### Importance sampling

\\-2 \log L\\ of such a fit is estimated by sequential importance
sampling on the expansion (3) [\[12\]](#ref-liu1996nonparametric). A
particle assigns the groups in turn, group \\i\\ to cluster \\T\\ with
probability proportional to the Ewens prior times the predictive density
given the preceding groups. With \\\mathcal{C}\_{i-1}\\ the partition of
these groups and \\Z(\mathcal{C})\\ the integral of the factors of the
assigned groups, the weight of a particle is

\\\zeta = \prod\_{i=1}^{G} \sum\_{T} \Pr(T \mid \mathcal{C}\_{i-1})\\
\frac{Z(\mathcal{C}\_{i-1} + T)}{Z(\mathcal{C}\_{i-1})} . \tag{18}\\

The mean \\\bar\zeta\\ over \\M\\ particles (`control$saem$particles`)
is unbiased for \\I\\, and the standard error of \\-2 \log L\\ is

\\\texttt{valueSE} = \frac{2\\ \operatorname{sd}(\zeta)}{\sqrt{M}\\
\bar\zeta} . \tag{19}\\

## Spike at a given value

For \\c\\ or \\\mu_0\\ other than 0 in (1), under a hyperprior, and with
`method = "quadrature"`,
[`em()`](https://dmodverse.github.io/dMod2/reference/em.md) evaluates
the data term of every subset separately instead of using one expansion
for all subsets. \\c = -\infty\\ corresponds to the model at rate 0; it
requires \\\eta_k\\ to enter the model only as a summand of an exponent
\\b^{(\cdots + \eta_k)}\\ with a numeric base \\b \> 1\\.

### Sum over subsets

Every subset \\F\\ of slab coordinates contributes a separate Laplace
integral at the mode \\\hat\eta_F\\ of

\\\begin{aligned} f_F(\eta_F) &= -2 \log L(\eta_F,\\ \eta\_{\bar F} =
c) + \sum\_{k \in F} \frac{(\eta_k - \mu_0)^2}{\tau^2} , \\ -2 \log Z_F
&= f_F(\hat\eta_F) + \|F\| \log \tau^2 + \log \bigl\| \tfrac12 H_F
\bigr\| , \end{aligned} \tag{20}\\

where \\H_F\\ is the Hessian of \\f_F\\ and \\Z = \sum_F \rho^{\|F\|}
(1 - \rho)^{K - \|F\|} Z_F\\. With \\\Pr(F \mid y)\\ the term of \\F\\
divided by \\Z\\ and \\C_F = 2 H_F^{-1}\\, the EM updates are

\\\rho \leftarrow \frac1K \sum_k (1 - p\_{0k}), \qquad \tau^2 \leftarrow
\frac{\sum_F \Pr(F \mid y) \sum\_{k \in F} \bigl\[ (\hat\eta\_{Fk} -
\mu_0)^2 + C\_{F,kk} \bigr\]} {\sum_F \Pr(F \mid y)\\ \|F\|} ,
\tag{21}\\

and the fixed effects minimize \\\sum_F \Pr(F \mid y)\\ f_F\\. Normal
random effects of the same grouping are included in every subset with
the prior \\\mathcal{N}(0, \Omega)\\.

### Phases and burn-in

The sum requires \\2^K\\ inner searches per step. It is preceded by two
less expensive phases, each an EM algorithm initialized at the estimates
and modes of the preceding phase:

| phase | data term | cost per step | fails where |
|----|----|----|----|
| `"meanfield"` | exact for the subsets it uses | \\K + 1\\ inner searches | candidates substitute for each other |
| `"ec"` | one Gaussian for all subsets | one evaluation per expansion | the start is far from the data |
| `"exact"` | exact for all subsets | \\2^K\\ inner searches | the subsets exceed `termBudget` |

In a burn-in before the phases, the fixed effects are fitted jointly
with the \\\eta_F\\ of one start subset \\F\\ at fixed hyperparameters.
\\F\\ contains each candidate with probability \\\rho\\, no candidate,
all candidates, or the specified ones.

### Mean field

The mean field approximation replaces the posterior of the indicators
\\z_k\\ by independent factors. It approximates \\\log Z_F\\ as linear
in \\z\\ around a reference subset \\R\\, based on the integrals (20) of
\\R\\ and of the subsets that differ from it in one coordinate:

\\\log Z_F \approx \log Z_R + \sum_k (z_k - z^R_k)\\ d_k , \qquad d_k =
\log Z\_{R \cup \\k\\} - \log Z\_{R \setminus \\k\\} . \tag{22}\\

\\e^{d_k}\\ is a Bayes factor, the ratio of the marginal likelihoods of
two models, each integrated over the prior of the model parameters: here
coordinate \\k\\ in the slab against \\k\\ at the spike. It converts the
prior odds of the slab into the posterior odds and is below 1 where the
improvement of the fit does not compensate for the width of the slab.
The inclusion probability is

\\1 - p\_{0k} = \frac{\rho\\ e^{d_k}}{1 - \rho + \rho\\ e^{d_k}} .
\tag{23}\\

\\R\\ is updated to the coordinates with \\1 - p\_{0k} \> \tfrac12\\
until it no longer changes. The approximation neglects the interactions
between the coordinates. These vanish where two candidates act on
separate data and are large for candidates that substitute for each
other, such as two routes to the same effect. In the latter case, mean
field evaluates the improvement by each candidate as if the other were
absent and overestimates the probability of both together, while EC and
the exact sum distribute the posterior between them.

### Expectation consistent approximation in the rate

Phase `"ec"` is the approximation (9) in a coordinate in which the spike
is 0: \\u_k = \eta_k - c\\, or for \\c = -\infty\\ the rate \\u_k =
b^{\eta_k}\\ with a log-normal slab. The data term is approximated by a
Gaussian in \\u\\, expanded first at the mode and then at the EC mean
until the expansion is stable. The Gaussian includes the interactions of
all coordinates but is valid only near the data; from initial values far
from the data, EC may not converge.

### SAEM and quadrature

SAEM samples the indicators by the moves of [spike-and-slab random
effects](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#spike-and-slab-random-effects)
with spike \\c\\ and slab mean \\\mu_0\\; the Metropolis-Hastings step
ensures that the sampled posterior is exact. `method = "quadrature"`
replaces the Laplace integral of every subset of non-negligible weight
by an [adaptive sparse
grid](https://dmodverse.github.io/dMod2/articles/methods-nlme.html#adaptive-sparse-grid-quadrature)
with nodes \\\eta_i\\ and weights \\w_i\\,

\\Z_F \approx (2\pi\tau^2)^{-\|F\|/2} \sum_i w_i\\ e^{-f_F(\eta_i)/2} ,
\tag{24}\\

and minimizes the resulting \\-2 \log L\\ over all parameters by
trust-region steps on fixed nodes, which are then rebuilt.

## Hyperpriors

Empirical Bayes estimates hyperparameters by maximizing the marginal
likelihood of the same data. For one or few groups, \\\rho\\ and
\\\tau\\ are then determined by the \\K\\ deviations of a block:

- \\\rho\\ is estimated at 0 or 1 with positive probability
  [\[13\]](#ref-scott2010bayes). With \\B_k\\ the Bayes factor of
  deviation \\k\\, the update (21) converges to 1 near \\\rho = 1\\
  where \\\frac1K \sum_k 1 / B_k \< 1\\, and the prior odds no longer
  penalize the number of candidates.
- \\\tau\\ adapts to the modes. The Occam term \\\|F\| \log \tau^2 +
  \log \|\tfrac12 H_F\|\\ of (20) penalizes a deviation of posterior
  variance \\V\\ by about \\\log(\tau^2 / V)\\ for the width of the
  prior relative to the posterior. As \\\tau\\ adapts to the modes, this
  penalty decreases.

A hyperprior, a prior on a hyperparameter, replaces the estimate:

| situation | `prob` | `tau` |
|----|----|----|
| many groups | estimated (`NULL`) | estimated (`NULL`) |
| one group or few, no prior knowledge | `betaPrior(1, 1)` | [`halfCauchyPrior()`](https://dmodverse.github.io/dMod2/reference/betaPrior.md) with the scale of a typical effect |
| a known effect size | `betaPrior(1, 1)` | given, with `mean` at that size, so that the slab represents the presence of the effect |

### Inclusion probability under a beta prior

`spikeSlab(prob = betaPrior(a, b))` integrates \\\rho\\ out. The number
of the \\K\\ deviations of a block in the slab then follows a
beta-binomial distribution, and a subset of \\n\\ deviations has the
prior weight

\\W(n) = \frac{B(a + n,\\ b + K - n)}{B(a, b)} , \qquad W(n) =
\frac{1}{(K + 1) \binom{K}{n}} \text{ for } a = b = 1 . \tag{25}\\

Under Beta(1, 1) every number of deviations in the slab is equally
likely, the multiplicity correction of [\[13\]](#ref-scott2010bayes):
with an increasing number of candidates, each candidate requires
stronger evidence. \\W\\ depends on the count over all groups of the
block, so the groups no longer factorize. With \\T_g(n)\\ the sum of the
terms of group \\g\\ with \\n\\ deviations in the slab and \\\*\\ the
convolution in \\n\\,

\\I = \sum_n W(n)\\ (T_1 \* T_2 \* \cdots \* T_G)(n) . \tag{26}\\

SAEM and quadrature support a beta prior only for deviations of one
group. `fit$slab` reports the posterior mean \\(a + \bar n) / (a + b +
K)\\ of \\\rho\\ and the 95 % interval of \\\mathrm{Beta}(a + \bar n,\\
b + K - \bar n)\\, \\\bar n\\ the expected number in the slab.

### Slab width under a scale prior

With a scale prior on \\\tau\\,
[`halfCauchyPrior()`](https://dmodverse.github.io/dMod2/reference/betaPrior.md)
[\[14\]](#ref-gelman2006prior), [\[15\]](#ref-polson2012half) or
[`halfNormalPrior()`](https://dmodverse.github.io/dMod2/reference/betaPrior.md),
or with `invGammaPrior(shape, rate)` on \\\tau^2\\, the M-step of (21)
becomes the posterior mode

\\\hat\tau = \arg\min\_\tau\\ \bar n \log \tau^2 + \frac{S}{\tau^2} - 2
\log p(\tau) , \tag{27}\\

where \\S\\ is the numerator of the \\\tau^2\\ update in (21) and \\p\\
the prior density, for the inverse gamma prior in \\\tau^2\\.
`fit$value` includes \\-2 \log p(\hat\tau)\\, and `fit$hyperprior`
contains this term separately.

With `integrate = TRUE` the phase `"exact"` integrates over \\\log
\tau\\ by Gauss-Hermite quadrature instead, at the cost of seven exact
sums per step. This option is available for one block per fit and not
with `method = "quadrature"`. The prior is then part of the integral.

## References

\[1\]

T. J. Mitchell and J. J. Beauchamp, “Bayesian variable selection in
linear regression,” *Journal of the American Statistical Association*,
vol. 83, no. 404, pp. 1023–1032, 1988, doi:
[10.1080/01621459.1988.10478694](https://doi.org/10.1080/01621459.1988.10478694).

\[2\]

E. I. George and R. E. McCulloch, “Variable selection via Gibbs
sampling,” *Journal of the American Statistical Association*, vol. 88,
no. 423, pp. 881–889, 1993, doi:
[10.1080/01621459.1993.10476353](https://doi.org/10.1080/01621459.1993.10476353).

\[3\]

R. Tibshirani, “Regression shrinkage and selection via the lasso,”
*Journal of the Royal Statistical Society: Series B*, vol. 58, no. 1,
pp. 267–288, 1996, doi:
[10.1111/j.2517-6161.1996.tb02080.x](https://doi.org/10.1111/j.2517-6161.1996.tb02080.x).

\[4\]

A. L. Hauber, M. Rosenblatt, and J. Timmer, “Uncovering specific
mechanisms across cell types in dynamical models,” *PLOS Computational
Biology*, vol. 19, no. 9, p. e1010867, 2023, doi:
[10.1371/journal.pcbi.1010867](https://doi.org/10.1371/journal.pcbi.1010867).

\[5\]

M. Opper and O. Winther, “Expectation consistent approximate inference,”
*Journal of Machine Learning Research*, vol. 6, pp. 2177–2204, 2005,
Available: <https://jmlr.org/papers/v6/opper05a.html>

\[6\]

T. Heskes, M. Opper, W. Wiegerinck, O. Winther, and O. Zoeter,
“Approximate inference techniques with expectation constraints,”
*Journal of Statistical Mechanics: Theory and Experiment*, vol. 2005,
no. 11, p. P11015, 2005, doi:
[10.1088/1742-5468/2005/11/P11015](https://doi.org/10.1088/1742-5468/2005/11/P11015).

\[7\]

A. P. Dempster, N. M. Laird, and D. B. Rubin, “Maximum likelihood from
incomplete data via the EM algorithm,” *Journal of the Royal Statistical
Society: Series B*, vol. 39, no. 1, pp. 1–38, 1977, doi:
[10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x).

\[8\]

K. Lange, “A quasi-Newton acceleration of the EM algorithm,” *Statistica
Sinica*, vol. 5, no. 1, pp. 1–18, 1995, Available:
<https://www3.stat.sinica.edu.tw/statistica/j5n1/j5n11/j5n11.htm>

\[9\]

M. Jamshidian and R. I. Jennrich, “Acceleration of the EM algorithm by
using quasi-Newton methods,” *Journal of the Royal Statistical Society:
Series B*, vol. 59, no. 3, pp. 569–587, 1997, doi:
[10.1111/1467-9868.00083](https://doi.org/10.1111/1467-9868.00083).

\[10\]

J. Pitman, *Combinatorial stochastic processes*, vol. 1875. in Lecture
notes in mathematics, vol. 1875. Berlin, Heidelberg: Springer, 2006.
doi: [10.1007/b11601500](https://doi.org/10.1007/b11601500).

\[11\]

R. M. Neal, “Markov chain sampling methods for Dirichlet process mixture
models,” *Journal of Computational and Graphical Statistics*, vol. 9,
no. 2, pp. 249–265, 2000, doi:
[10.1080/10618600.2000.10474879](https://doi.org/10.1080/10618600.2000.10474879).

\[12\]

J. S. Liu, “Nonparametric hierarchical Bayes via sequential
imputations,” *The Annals of Statistics*, vol. 24, no. 3, pp. 911–930,
1996, doi:
[10.1214/aos/1032526949](https://doi.org/10.1214/aos/1032526949).

\[13\]

J. G. Scott and J. O. Berger, “Bayes and empirical-Bayes multiplicity
adjustment in the variable-selection problem,” *The Annals of
Statistics*, vol. 38, no. 5, pp. 2587–2619, 2010, doi:
[10.1214/10-AOS792](https://doi.org/10.1214/10-AOS792).

\[14\]

A. Gelman, “Prior distributions for variance parameters in hierarchical
models,” *Bayesian Analysis*, vol. 1, no. 3, pp. 515–534, 2006, doi:
[10.1214/06-BA117A](https://doi.org/10.1214/06-BA117A).

\[15\]

N. G. Polson and J. G. Scott, “On the half-Cauchy prior for a global
scale parameter,” *Bayesian Analysis*, vol. 7, no. 4, pp. 887–902, 2012,
doi: [10.1214/12-BA730](https://doi.org/10.1214/12-BA730).
