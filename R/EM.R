# Entry points of mixed-effects fits: em() for one fit, msem() for a multistart. Both build the
# estimation design from the objective of the data and the random effects of the parameter
# transformation, and maximize the marginal likelihood over the random effects.


#' Mixed-effects fit by marginal maximum likelihood
#'
#' @description
#' Fits a mixed-effects model: the random effects introduced into the parameter
#' transformation by [insert()] with effect formulas are integrated out, and the
#' fixed parameters and the hyperparameters of the random effects are estimated by
#' maximizing the marginal likelihood.
#'
#' A group, a level of the grouping of a random term such as a patient or a
#' cell line, may comprise several conditions, which share the random effects of
#' the group. Normal, spike-and-slab and Dirichlet-process random effects of one
#' grouping may be combined. Random terms over several groupings, nested or
#' crossed, are normal and integrated per connected component of the conditions.
#' Nested groupings, such as occasions within subjects, `(1 | ID) + (1 | ID:OCC)`,
#' are fitted by every method, crossed ones by `"focei"`.
#'
#' Methods:
#' \describe{
#'   \item{`"focei"`}{Laplace approximation at the conditional modes with the
#'     exact derivative of the volume term. The default, and the method for
#'     crossed groupings; also for spike-and-slab and Dirichlet-process
#'     random effects (at most 14 groups).}
#'   \item{`"quadrature"`}{adaptive sparse-grid quadrature around the modes,
#'     started from the FOCEI fit; section Quadrature. Also for spike-and-slab
#'     random effects alone, per subset; section Sparse random effects.}
#'   \item{`"laplaceEM"`}{ECM on the Laplace approximation with the
#'     covariance-corrected update of `Omega`; -2 log L at the estimate is the
#'     adaptive quadrature, with `tol`, `maxLevel`, `maxNodes` and `pruneTol`
#'     of `control$quadrature`.}
#'   \item{`"saem"`}{stochastic-approximation EM, also for spike-and-slab and
#'     Dirichlet-process random effects; section SAEM. With many structural
#'     parameters and sparse random effects convergence to the optimum from random
#'     starts is not reliable; a start from a `"focei"` fit,
#'     `em(obj, random, fit, method = "saem")`, verifies that fit without the
#'     Laplace approximation.}
#' }
#'
#' @param obj Objective of the data, [normL2()] or [normT()] of the model
#'   `g * x * p`, without terms for the random effects.
#' @param random The random effects, [randomEffects()] of the parameter
#'   transformation or of `p`.
#' @param init Named numeric start values of the parameters of `obj` that are
#'   neither random effects nor created by the effect formulas (those start at 0).
#'   Start values may also be given for those and for the hyperparameters:
#'   `omega_<a>_<a>`, the log of the diagonal entry of the Cholesky factor of
#'   `Omega` (the log standard deviation of an uncorrelated random effect), and
#'   `omega_<a>_<b>`, the entry in row `a` and column `b` below the diagonal, with
#'   `a` and `b` the stems of the random effects without `eta_`, as in
#'   `omega_cl_cl`; `prob_*` and `tau_*` (spike and slab), `concentration_*` and
#'   `tau_*` (Dirichlet process), named `<kind>_<grouping>` and numbered `_1`,
#'   `_2`, ... where a grouping has several blocks. An `em` fit as `init` supplies
#'   the start: the estimates, `fixed` values and random effects of that fit,
#'   except those set to 0, and with sparse random effects the inner modes.
#' @param fixed Named numeric of parameters held fixed.
#' @param method `"focei"` (default), `"quadrature"`, `"laplaceEM"` or
#'   `"saem"`.
#' @param control List of options; other entries are an error.
#'   \describe{
#'     \item{`sd`}{start of the standard deviations of the random effects,
#'       default 0.3.}
#'     \item{`inner`}{`"nested"` (default) computes the modes at every evaluation
#'       of the outer search; `"sqp"` performs `sqpIterlim` iterations of the
#'       inner search from the modes predicted along d eta / d theta, with value
#'       and gradient corrected to first order for the remaining eta gradient,
#'       until the outer search stops, and then continues with the nested search,
#'       so that the estimates are those of the nested search. Applies to FOCEI
#'       and to spike-and-slab and Dirichlet-process random effects.}
#'     \item{`innerControl`}{the trust region of the modes: `rinit` and `rmax`,
#'       the initial and largest radius (default 1 and 10); `iterlim`, default
#'       1000, a bound attained only where the search of a group does not
#'       converge; `steptol`, default 1e-8, the Newton step at which the search
#'       stops; `mtol`, default 1e-12, the predicted change of -2 log L, relative
#'       to -2 log L, at which a step on the boundary of the region terminates the
#'       search; `eigenFloorRelative`, default 1e-10, the floor of the eigenvalues
#'       of the inner Hessian relative to their mean (one grouping); `sqpIterlim`,
#'       default 2, the inner iterations per evaluation with `inner = "sqp"`. With
#'       spike-and-slab and Dirichlet-process random effects only `sqpIterlim`
#'       applies. Other entries are an error.}
#'     \item{`trustControl`}{the outer trust region; the search stops where the
#'       predicted change of -2 log L is below `mtol`, default 1e-5. A run of
#'       FOCEI of one grouping that stagnates counts as converged where the full
#'       Newton step predicts at most `sqrt(mtol)`. Accepts `ftol`, `mtol`, `gtol`
#'       and `xtol` flat or in `tolControl`. With random effects over several
#'       groupings the outer search is [trust()], and every argument of [trust()]
#'       is accepted, including `hessianMethod`, `phases` and `qnControl`; FOCEI
#'       of one grouping uses `rinit`, `rmax`, `iterlim`, `ftol` and `mtol`. Other
#'       entries are an error.}
#'     \item{`secondOrderCorrection`}{the derivative of the volume term,
#'       default `TRUE`.}
#'     \item{`derivMode`}{computation of the second derivatives of the volume term
#'       in FOCEI: `"forward-reverse"` (default), sweeps for models built with
#'       `derivMode = c("reverse", "forward-reverse")`, or `"forward-forward"`,
#'       the second-order sensitivities of models built with
#'       `derivMode = "forward-forward"`. If the model lacks the requested mode,
#'       the other one is used, with a message. Quadrature, SAEM and Laplace-EM
#'       use the same modes for the Hessian of the data at the nodes; by default
#'       `"forward-reverse"` for four or more parameters that affect the states
#'       and are not mu-referenced, `"forward-forward"` for fewer, and
#'       Gauss-Newton where the model has neither.}
#'     \item{`boundary`}{the largest increase of -2 log L at which a variance is
#'       set to 0, default 0.1, `FALSE` for none. With one grouping and several
#'       blocks, a normal random effect that alone forms a block and whose
#'       estimated standard deviation is below 0.1 is removed and the fit repeated
#'       from the estimates; where -2 log L increases by at most `boundary`, that
#'       fit is returned, with the hyperparameter named in `boundary`.}
#'     \item{`quadrature`, `saem`, `sparseFit`}{lists of the sections
#'       Quadrature, SAEM and Sparse random effects; other entries are an error.}
#'   }
#' @param cores Number of cores over the groups and conditions inside the
#'   fit, by default the option `dMod2.cores`; with 1 no threads are started.
#' @param verbose Logical; print the progress of the iterative methods.
#'   Default `TRUE`.
#' @param sparse `"auto"` (default), `TRUE` or `FALSE`: the outer trust region
#'   of FOCEI over normal random effects on the sparse Gauss-Newton Hessian.
#'   `"auto"` decides as [trust()] does.
#' @return An object of class `em` with, among others:
#'   \describe{
#'     \item{`argument`, `value`, `gradient`, `hessian`}{the estimates, -2 log
#'       L of the marginal likelihood with gradient and Hessian (a sparse
#'       `Matrix` on the sparse path, `NULL` with spike-and-slab or
#'       Dirichlet-process random effects); on the sparse path `lowrank`, the
#'       part of the Hessian stored separately (see [objlist()]).}
#'     \item{`information`}{with spike-and-slab random effects the
#'       empirical information that gives the standard errors: `G / (G - 1)`
#'       times the sum of the outer products of the centered scores of the `G`
#'       groups, of rank at most `G - 1`, plus half the curvature of the terms
#'       without random effects (conditions outside every group, priors) by
#'       their expected information (`hessian = "expected"`, see [dModfn]),
#'       positive semidefinite. It is not the Hessian of the marginal -2 log L
#'       and is singular where the scores and those terms span fewer directions
#'       than there are parameters. [vcov()][vcov.em] inverts it where it is
#'       positive definite.}
#'     \item{`converged`, `iterations`}{the convergence of the outer search
#'       and the iterations; with several groupings also `phaseIterations` of
#'       [trust()].}
#'     \item{`innerIterations`, `sqpIterations`}{with FOCEI and sparse random
#'       effects the iterations of the inner searches summed over the groups and
#'       evaluations, and with `control$inner = "sqp"` the outer iterations on
#'       inexact modes.}
#'     \item{`Omega`, `omega`}{the covariance of the normal random effects,
#'       their standard deviations and correlations with standard errors.}
#'     \item{`random`}{per group the modes with conditional standard errors;
#'       for spike-and-slab and Dirichlet-process random effects also the
#'       cluster, 0 for the population value, and the posterior probability
#'       `p0` of a deviation of 0; a column `data` where a sparse random effect
#'       does not affect any data of the group; such an effect remains at 0 with
#'       the prior.}
#'     \item{`slab`}{the hyperparameters of the spike-and-slab and
#'       Dirichlet-process blocks; with hyperpriors also `lower` and `upper`, the
#'       95 % interval of a `prob` integrated out or a `tau` integrated over, and
#'       `prior`, the hyperprior.}
#'     \item{`hyperprior`}{with a scale prior on `tau`, -2 log of the prior
#'       density at the estimate, which is also included in `value`.}
#'     \item{`valueSE`}{the standard error of `value` where it comes from
#'       importance sampling.}
#'     \item{`coupling`}{`"expectationConsistent"` where a group required it,
#'       otherwise `NULL`.}
#'     \item{`phases`}{with spike-and-slab random effects of a given `mean` or
#'       `spike`, a row per phase: `approx` (`"burnin"` for the burn-in),
#'       `iterations` (0 for a skipped phase), `value` (-2 log L of the
#'       approximation, for the burn-in data plus penalty), `converged`,
#'       `seconds` and `failed`, the subsets of weight 0.}
#'     \item{`burnin`}{the spike-and-slab random effects in the slab at the
#'       start of the burn-in, `NULL` without burn-in.}
#'     \item{`boundary`}{the hyperparameters set to 0, see `control`.}
#'     \item{`etaModes`, `etaSE`, `shrinkage`}{the modes of the random effects per
#'       group, their conditional standard errors, and per random effect
#'       1 - SD(modes) / SD from Omega.}
#'     \item{`certificate`}{with method `"quadrature"` per group the
#'       importance-sampling check at the estimate, section Quadrature.}
#'   }
#'   Methods: `print`, `summary`, `coef`, `vcov`, [confint][confint.em],
#'   [logLik][logLik.em], [residuals][residuals.em], [predict][predict.em],
#'   `plot`.
#' @section Quadrature:
#' Method `"quadrature"` alternates between placing the nodes around the
#' modes at the current parameters and one trust step over every parameter on
#' these frozen nodes. The nodes of the mu-referenced fixed effects are frozen
#' in `phi = X beta + eta`. Entries of `control$quadrature`:
#' \describe{
#'   \item{`tol`}{allowed change of -2 log L by the next refinement, default
#'     0.1, split over the groups. Each group starts from the Smolyak grid of
#'     the stage and the grid of the last rebuild, and refines it
#'     dimension-adaptively (Gerstner and Griebel 2003): the forward neighbors
#'     of the grid are evaluated, the sum of their absolute changes of -2 log L
#'     is the error, and the
#'     neighbor of largest change is added to the grid until the error is within
#'     `tol / G`. A grid therefore refines only the directions in which the
#'     integrand departs from the Gaussian of the grid. Where the next refinement
#'     exceeds `maxNodes`, the evaluated neighbors are added to the grid and their
#'     change is the error estimate. With `Inf` the grids of the stages are not
#'     refined. Gradient and Hessian at the estimate, and with them the standard
#'     errors, are computed on grids with a tenth of `tol`.}
#'   \item{`levels`}{the stages, default `K + 1` with `K` the number of random
#'     effects of a group, with nested groupings of the subject and all
#'     occasions, so that `K` differs between subjects; level `K + s` integrates polynomials of total
#'     degree `2 s + 1` exactly.}
#'   \item{`maxLevel`, `maxNodes`}{highest level, default `K + 8`, and the
#'     largest number of evaluated nodes per group, default 1000; the level of
#'     an adaptive grid is that of the smallest Smolyak grid containing it. A
#'     group whose error exceeds `tol / G` at the highest level within both is
#'     capped. Column `capped` of `stageTrace` counts the capped groups; attribute
#'     `"levels"` of `stageTrace` and the `certificate` list level, level error
#'     and cap per group.}
#'   \item{`tolDecrement`}{a stage ends when a Newton step on the rebuilt
#'     nodes would decrease -2 log L by less than this, default 1e-4 (`stopReason`
#'     `"decrement"`), or when -2 log L increased after a step on nodes of
#'     unchanged levels whose predicted decrease lies within the level error and
#'     within the difference between the frozen and the rebuilt nodes
#'     (`"resolution"`); after a step with a larger predicted decrease the step is
#'     halved. `converged` means stationary at the levels reached, capped ones
#'     included; the fit returns the iterate of lowest -2 log L on the highest
#'     levels.}
#'   \item{`maxECMPerStage`, `cm1Control`, `maxCm1Iter`}{rebuilds per stage
#'     (default 10, `stopReason` `"iterlim"` where this limit is reached),
#'     [trust()] settings and iterations of a step (default 30).}
#'   \item{`maxRecenter`}{shifts of a grid from the mode to the posterior mean and
#'     covariance computed on that grid, repeated until they agree with the grid,
#'     default 5; methods article, section Quadrature.}
#'   \item{`pruneTol`}{nodes whose weight lies this much in log below the
#'     largest are discarded, default `Inf`.}
#'   \item{`hessian`}{`FALSE` omits the Hessian at the estimate of `"quadrature"`,
#'     `"saem"` and `"laplaceEM"`, which requires the second derivatives at every
#'     node; the fit then has no standard errors. [msem()] fits every start
#'     without it and computes it for the best fit.}
#'   \item{`certificate`}{`FALSE`, or a list of `points` (default 256) and
#'     `seed` (default 1): importance sampling at the estimate from a t5
#'     proposal at the center and covariance of the grid of each group. A group is flagged where the two
#'     -2 log L differ by more than three standard errors plus the error the
#'     level of the group allows, or the Pareto shape of the weights exceeds 0.7.}
#'   \item{`epsECM`, `maxECM`}{for `"laplaceEM"`: the extrapolated distance to
#'     the fixed point at which it stops, default 1e-5, and the iteration limit,
#'     default 200.}
#' }
#' @section SAEM:
#' The random effects are drawn by Metropolis steps with random-walk and
#' independence proposals, the latter Cauchy at the conditional modes. The
#' mu-referenced fixed effects and `Omega` are computed in closed form from
#' Robbins-Monro averages of the sufficient statistics, the other parameters by
#' Newton steps on averaged quadratic models. With normal random effects alone,
#' the draws after `2 * window` averaging iterations are performed at fixed
#' parameters and yield the score of the marginal likelihood; a Newton step with
#' the quadrature Hessian updates the parameters where the score is significant.
#' Entries of `control$saem`:
#' \describe{
#'   \item{`nBurnin`, `nEM`}{at most that many burn-in and averaging
#'     iterations, default 200 and 300.}
#'   \item{`nMcmc`, `nLaplace`}{random-walk and independence steps per
#'     iteration, default 3 each; `nLaplace` with normal random effects alone.
#'     With nested groupings the random-walk steps cycle through the groupings, at
#'     least once each, with acceptance per group of the grouping.}
#'   \item{`laplaceEvery`, `laplaceScale`}{iterations between refreshes of the
#'     modes, default 5, with normal random effects alone, and the factor of the
#'     proposal covariance, default 1.5, also of the slab value of an indicator
#'     move.}
#'   \item{`window`, `mcTol`}{the burn-in ends when no parameter has a
#'     significant slope over the last `window` iterations (default 25), the
#'     averaging when the expected increase of -2 log L from the Monte Carlo error
#'     is below `mcTol` (default 0.05), the draws span at least 50 autocorrelation
#'     times, the last Newton step decreases -2 log L by at most `4 * mcTol` and
#'     the Hessian is positive definite; `converged` reports whether these
#'     criteria are satisfied within `nEM`.}
#'   \item{`particles`}{the particles of the sequential importance sampling
#'     of -2 log L with Dirichlet-process random effects, default 500.}
#'   \item{`cm1Control`}{[trust()] settings of the Newton steps of the other
#'     parameters, default one iteration per SAEM iteration.}
#'   \item{`nFlip`}{with spike-and-slab random effects the sweeps over the
#'     indicators per iteration, default 1.}
#'   \item{`nodes`}{Gauss-Hermite nodes of the slab mass of an indicator, 3
#'     (default) or 5.}
#'   \item{`integral`}{`"importance"` computes -2 log L by importance sampling
#'     over the partitions also where Dirichlet-process random effects beside
#'     spike-and-slab ones allow the exact sum.}
#' }
#' With normal random effects alone, -2 log L at the estimate is the
#' adaptive quadrature, and `tol`, `maxLevel`, `maxNodes`, `pruneTol` and `hessian` of
#' `control$quadrature` apply to it.
#' With spike-and-slab or Dirichlet-process random effects the averaging comprises
#' `nEM` iterations. A sweep of Metropolis-Hastings moves visits every indicator
#' of a group once, in random order and for all groups at once, with the slab
#' value integrated out: the other slab values of the group follow along the
#' regression of the local quadratic model of the data, the slab mass on that line
#' is a Gauss-Hermite sum with the exact model at the nodes, and the proposal
#' draws the indicator from the resulting conditional inclusion probability and
#' the slab value from the local Gaussian; the independence Metropolis-Hastings
#' step preserves the exact posterior. `nMcmc` random-walk steps update the slab
#' values of every group jointly. `prob` and `tau` are computed in closed form
#' from the averaged conditional inclusion probabilities and slab second moments
#' of the sweeps, not from the drawn indicators; the start value of an estimated
#' `tau` is at least the largest group mode under the slab alone. An `em` fit as
#' `init` starts the chain at the selected random effects of that fit instead,
#' which verifies a FOCEI optimum by SAEM. The acceptance rates of births, deaths
#' and random-walk steps per iteration are columns of `stageTrace`. A Gibbs sweep
#' draws the clusters of the Dirichlet-process random effects (Neal 2000,
#' algorithm 8). The reported clusters are the most frequent partition of the late
#' draws, a spike-and-slab random effect is selected where the mean conditional
#' inclusion probability of the late sweeps is above 1/2, `p0` one minus that
#' mean. -2 log L is that of `method = "focei"` at the estimate; with
#' Dirichlet-process random effects alone, or beside spike-and-slab ones on more
#' than 14 groups, by importance sampling over the partitions, with `valueSE`.
#' @section Sparse random effects:
#' With spike-and-slab random effects of the default `spike = 0, mean = 0` or
#' Dirichlet-process random effects, `method = "focei"` optimizes the parameters
#' and hyperparameters jointly in one trust region. The integral of a group is
#' exact where the data do not couple the factors and the sum over the subsets of
#' the spike-and-slab random effects of the group stays within a budget of nodes;
#' otherwise it is the expectation consistent (EC) approximation, and a trial
#' point at which EC does not converge is a failed evaluation. Entries of
#' `control$sparseFit`:
#' \describe{
#'   \item{`maxOuter`}{iterations of the trust region, default 200.}
#'   \item{`trustControl`}{the [trust()] settings of the outer search. The modes
#'     are computed as in FOCEI, by the group kernel, until the Gauss-Newton step
#'     is below 1e-8; of `control$innerControl` only `sqpIterlim` applies.}
#'   \item{`burnin`, `phases`, `termBudget`, `ec`}{of the sum over subsets,
#'     see below.}
#' }
#'
#' Spike-and-slab random effects with `mean` or `spike` other than 0, or with
#' a hyperprior ([betaPrior()]), see [spikeSlab()], are handled by a separate path
#' of `method = "focei"`, in combination with normal random effects of the same
#' grouping but not with Dirichlet-process ones. The integral of a group is the
#' sum over all subsets of the spike-and-slab random effects, each subset a
#' Laplace integral over the normal random effects and the slab ones of the subset
#' at the inner mode, the other random effects at the spike; `spike = -Inf`
#' switches the parameter off. The fixed effects and hyperparameters are estimated
#' by EM: `prob` is the mean inclusion probability, `tau^2` the mean squared
#' deviation from `mean` under the slab, and the fixed effects minimize the data
#' term plus slab prior summed over the subsets with their weights, jointly with
#' the subset modes; the log determinant of the Laplace integral enters the
#' weights only; Omega is the mean of the posterior second moments of the normal
#' random effects, restricted to the block structure. The `p0` column of the
#' random table is the posterior probability of the spike.
#'
#' `method = "saem"` draws these random effects by the moves of section SAEM: a
#' spike at `-Inf` leaves the other slab values unchanged, and a move into the
#' slab proposes from the Laplace approximation of the coordinate given the
#' others, by Newton steps on the model. The reported -2 log L is the sum over
#' subsets of `method = "focei"` at the estimate; a combination with
#' Dirichlet-process random effects is refused.
#'
#' `method = "quadrature"` follows the same path for every model with
#' spike-and-slab random effects, the default `spike = 0` included, after EM on
#' the Laplace integrals has converged to the fixed point. Every subset of Laplace
#' weight above 1e-8 of the largest is integrated on a dimension-adaptive sparse
#' grid from the inner mode, recentered at the posterior moments, as in section
#' Quadrature; the tolerance is `control$quadrature$tol / G` (default 0.1 / G) for
#' a group and \eqn{1 / w} times that value for a subset of relative weight
#' \eqn{w}, so that subsets of low weight remain on the first grid; the other
#' subsets retain the Laplace value. Then every parameter, the Cholesky parameters
#' of Omega and the estimated `prob` and `tau` included, is updated by trust steps
#' on the frozen nodes, which are rebuilt after each step until a Newton step
#' would decrease -2 log L by less than `tolDecrement` (`stopReason`
#' `"decrement"`). Of `control$quadrature` this path uses `tol`, `maxLevel`,
#' `maxNodes` and `maxRecenter` (per subset), `tolDecrement`, `maxECMPerStage`,
#' `cm1Control` and `maxCm1Iter`.
#'
#' `phases` lists the approximations of the sum over subsets in the order of
#' execution, each started from the estimates and inner modes of the preceding
#' phase: a character vector, or a named list whose entries set `maxECM`, the ECM
#' iterations (default 200), and `epsECM`, the largest change of an estimate at
#' which the phase ends (default 1e-2, in the last phase 1e-6). Each name may
#' occur at most once; default `c("meanfield", "ec", "exact")`:
#' \describe{
#'   \item{`"meanfield"`}{factorized inclusion per random effect, from the
#'     Laplace integrals of a reference subset and of the subsets that differ
#'     from it in one random effect; the reference is the subset of inclusion
#'     above 1/2. A subset whose inner search fails has weight 0.}
#'   \item{`"ec"`}{EC for every group, see below.}
#'   \item{`"exact"`}{the sum over all subsets. Where the subsets summed over
#'     the groups exceed `termBudget` (default 4096), the phase is skipped and
#'     the fit ends with phase `"ec"`; without it, an error.}
#' }
#' `burnin` fits the fixed effects first, with `prob`, `tau` and `Omega` held
#' fixed, in one trust region at the joint mode of a start subset of the
#' spike-and-slab random effects in the slab, the prior densities as penalty; the
#' others remain at the spike. `FALSE` (default) no burn-in, `TRUE` the defaults,
#' or a list of `start`, `"random"` (default, each in the slab with probability
#' `prob`, drawn from the random number stream), `"spike"`, `"slab"` or the names
#' of the random effects in the slab, and `iterlim`, the trust iterations (default
#' 200). The first phase starts from that subset. The fit reports `burnin`, the
#' start subset. `converged` is that of the last phase; an error names the phase.
#'
#' EC is the
#' expectation consistent approximation in a coordinate in which the spike is 0: the rate
#' \eqn{b^\eta}{b^eta} for `spike = -Inf`, where the slab is log-normal, and
#' \eqn{\eta}{eta} minus the spike else. The data term is a Gaussian in that
#' coordinate, expanded first at the mode with the random effects of inclusion
#' above 1/2 in the preceding step in the slab (all of them in the first step),
#' and then repeatedly at the EC mean until the expansion is stable; normal random
#' effects enter it exactly, without sites. For these groups the update of the
#' fixed effects is based on the subset of inclusion probability above 1/2.
#' Entries of `control$sparseFit$ec`: `nodes` of the Gauss-Hermite rule of the
#' log-normal slab (40), `maxSweeps` (500) and `tolSweep` (1e-5, the change of the
#' marginal means in standard deviations), `maxRelinearize` (30) and
#' `tolRelinearize` (1e-4, relative).
#'
#' @seealso [msem()], [randomEffects()], [insert()]; the guide chapters
#'   [Nonlinear mixed-effects models](https://dmodverse.github.io/dMod2/articles/guide-nlme.html) and
#'   [Sparse deviations](https://dmodverse.github.io/dMod2/articles/guide-sparse-deviations.html), the
#'   methods articles
#'   [Marginal likelihood of mixed-effects models](https://dmodverse.github.io/dMod2/articles/methods-nlme.html)
#'   and [Sparsity priors](https://dmodverse.github.io/dMod2/articles/methods-sparsity-priors.html).
#' @example inst/examples/em.R
#' @export
em <- function(obj, random, init = NULL, fixed = NULL,
               method = c("focei", "quadrature", "laplaceEM", "saem"),
               control = list(), cores = getOption("dMod2.cores", 1L), verbose = TRUE, sparse = "auto") {
  method <- match.arg(method)
  .checkEmControl(control)
  control$sparse <- .checkSparse(sparse, "em")
  cont <- .emContinue(obj, random, init, fixed)
  random <- cont$random; init <- cont$init; fixed <- cont$fixed
  design <- .emDesign(obj, random)
  .hyperpriorHint(design, names(fixed))
  start <- .emStart(design, init, fixed, sd = control$sd %||% 0.3)
  control$modes <- cont$modes
  control$selected <- cont$selected
  .withCores(cores, .emFit(design, start, fixed, method, control, verbose))
}

## Refuses entries of `control` and of the lists `sparseFit`, `sparseFit$ec`, `quadrature`, `saem` and
## `innerControl` that em() does not read.
.checkEmControl <- function(control) {
  known <- list(control = c("sd", "inner", "innerControl", "trustControl", "secondOrderCorrection", "derivMode",
                            "quadrature", "saem", "sparseFit", "boundary"),
                sparseFit = c("maxOuter", "trustControl", "termBudget", "burnin", "phases", "ec"),
                ec = c("nodes", "maxSweeps", "tolSweep", "maxRelinearize", "tolRelinearize"),
                quadrature = c("tol", "levels", "maxLevel", "maxNodes", "tolDecrement", "maxECMPerStage",
                               "cm1Control", "maxCm1Iter", "pruneTol", "certificate", "epsECM", "maxECM",
                               "maxRecenter", "hessian"),
                saem = c("nBurnin", "nEM", "nMcmc", "nLaplace", "laplaceEvery", "laplaceScale", "window", "mcTol",
                         "particles", "cm1Control", "nFlip", "nodes", "integral"),
                innerControl = c("rinit", "rmax", "iterlim", "mtol", "steptol", "eigenFloorRelative", "sqpIterlim"))
  for (k in names(known)) {
    x <- if (k == "control") control else if (k == "ec") control$sparseFit$ec else control[[k]]
    bad <- .setdiff(names(x), known[[k]])
    where <- if (k == "control") "control" else if (k == "ec") "control$sparseFit$ec" else paste0("control$", k)
    if (length(bad))
      stop("em: unknown entries of `", where, "`: ",
           paste(bad, collapse = ", "), ".", call. = FALSE)
  }
  .spikePhases(control$sparseFit)
  .spikeBurninOf(control$sparseFit)
  tb <- control$sparseFit$termBudget
  if (!is.null(tb) && !(is.numeric(tb) && length(tb) == 1L && !is.na(tb) && tb >= 0))
    stop("em: `control$sparseFit$termBudget` is one number of at least 0.", call. = FALSE)
  inner <- control[["inner"]]
  if (!is.null(inner) && !(length(inner) == 1L && inner %in% c("nested", "sqp")))
    stop("em: `control$inner` is \"nested\" or \"sqp\".", call. = FALSE)
  sq <- control$innerControl$sqpIterlim
  if (!is.null(sq) && !(is.numeric(sq) && length(sq) == 1L && is.finite(sq) && sq >= 1 && sq == round(sq)))
    stop("em: `control$innerControl$sqpIterlim` is one whole number of at least 1.", call. = FALSE)
  dm <- control$derivMode
  if (!is.null(dm) && !(length(dm) == 1L && dm %in% c("forward-reverse", "forward-forward")))
    stop("em: `control$derivMode` is \"forward-reverse\" or \"forward-forward\".", call. = FALSE)
  bd <- control$boundary
  if (!is.null(bd) && !isFALSE(bd) && !(is.numeric(bd) && length(bd) == 1L && is.finite(bd) && bd >= 0))
    stop("em: `control$boundary` is FALSE or one number of at least 0.", call. = FALSE)
}

## A message where a spike-and-slab block of a design with one group estimates prob or tau: from the few
## deviations of the block an estimate of prob tends to 0 or 1, one of tau follows the modes.
.hyperpriorHint <- function(design, fixed = character(0)) {
  if (!is.null(design$groupings) || length(design$groups) != 1L) return(invisible())
  estimated <- function(b, kind, prior) is.na(b[[kind]]) && is.null(prior) && !b$hyper[[kind]] %in% fixed
  one <- Filter(function(b) b$dist == "spikeSlab" &&
                  (estimated(b, "prob", b$probPrior) || estimated(b, "tau", b$tauPrior)), design$blocks)
  if (length(one))
    message("em: a spike-and-slab block of one group estimates prob or tau from the few deviations of the block; ",
            "spikeSlab(prob = betaPrior(), tau = halfCauchyPrior()) are priors for this case.")
  invisible()
}

## `expr` evaluated with `cores` cores over the conditions of an evaluation.
.withCores <- function(cores, expr) {
  old <- options(dMod2.cores = as.integer(cores))
  on.exit(options(old))
  expr
}


#' Multistart mixed-effects fit
#'
#' @description Runs [em()] from `fits` starts, the first at `init`, the others
#' perturbed by normal noise of standard deviation `sd` (on the log scale for
#' concentrations and slab standard deviations, on the logit scale
#' for slab probabilities), and returns the best fit. With the burn-in of
#' spike-and-slab random effects at `start = "random"`, each attempt also draws
#' the start subset; `set.seed()` reproduces the starts.
#'
#' @inheritParams em
#' @param fits Number of starts. Default 20.
#' @param cores Number of fits run in parallel, or `c(fits = , conditions = )`
#'   as in [mstrust()]: fits in parallel and cores inside each fit.
#' @param sd Standard deviation of the perturbation of the starts: one
#'   number for every parameter, or a vector named by the parameters it
#'   perturbs, the others retain their start value. Default 0.5.
#' @param retry Logical. If `TRUE` (default), a fit that fails with an error,
#'   for instance at a start where a steady state of [Pimpl()] has no stable
#'   root or in a phase of the sum over subsets (`control$sparseFit`), is
#'   repeated from a new perturbed start, up to `nTries` attempts.
#' @param nTries Maximum number of attempts per start, including the first.
#'   Default `10`.
#' @param verbose Logical. If `TRUE`, print the table of the starts; the fits
#'   print no progress. Default `FALSE`.
#' @param keepFits Logical. If `TRUE`, the result contains `fits`, the fit of
#'   every start, or the error message of a failed one, without the model; by
#'   `"quadrature"`, `"saem"` and `"laplaceEM"` only the best fit has the Hessian,
#'   unless `control$quadrature$hessian` is given. Default `FALSE`.
#' @param which Positions of the starts to fit, among the `fits` drawn. `NULL`
#'   (default) fits all. Tasks of [distributedComputing()] that set the same
#'   seed and fit disjoint parts fit the starts of one call, and `get()` combines
#'   their results into one.
#' @example inst/examples/msem.R
#' @return The fit with the smallest `value`, of class `em`, with
#'   `multistart`, a data frame with a row per start:
#'   \describe{
#'     \item{`start`}{the position of the start among the `fits` drawn.}
#'     \item{`value`, `converged`, `iterations`}{of the fit.}
#'     \item{`gradient`}{the largest absolute entry of the gradient at the end
#'       of the fit, `NA` where the fit omits the Hessian at the estimate.}
#'     \item{`tries`}{the number of attempts.}
#'     \item{`stop`}{the criterion that terminated the trust region, `"error"`
#'       where every attempt failed.}
#'     \item{`failures`}{the reasons for failed evaluations in the trust region,
#'       with their frequencies.}
#'     \item{`error`, `phase`, `boundary`}{the error of a failed start, the
#'       failed phase of the last attempt, the variances the fit set to 0.}
#'     \item{`subset`}{the random effects in the slab during the burn-in,
#'       separated by commas.}
#'     \item{`seconds`}{the time of the fit over all attempts.}
#'     \item{`mcGap`}{for `"saem"`: the last Monte Carlo gap of the fit, see
#'       [em()].}
#'     \item{the parameters}{the estimates of the fit, `NA` for a failed
#'       start or a variance the fit set to 0.}
#'   }
#'   [plotValues()] displays it as a waterfall plot, [print()][print.em] reports
#'   the number of starts within 0.1 of the best and of failed and unconverged
#'   starts.
#' @seealso [em()]
#' @export
msem <- function(obj, random, init = NULL, fixed = NULL,
                 method = c("focei", "quadrature", "laplaceEM", "saem"),
                 control = list(), fits = 20L, cores = 1L, sd = 0.5, verbose = FALSE, sparse = "auto",
                 retry = TRUE, nTries = 10L, keepFits = FALSE, which = NULL) {
  method <- match.arg(method)
  .checkEmControl(control)
  which <- .msemWhich(which, fits)
  control$sparse <- .checkSparse(sparse, "msem")
  cont <- .emContinue(obj, random, init, fixed)
  random <- cont$random; init <- cont$init; fixed <- cont$fixed
  design <- .emDesign(obj, random)
  .hyperpriorHint(design, names(fixed))
  center <- .emStart(design, init, fixed, sd = control$sd %||% 0.3)
  control$modes <- cont$modes
  control$selected <- cont$selected
  # the starts leave out the Hessian at the estimate, which only the best fit gets
  deferred <- method %in% c("quadrature", "saem", "laplaceEM") && is.null(control$quadrature$hessian)
  if (deferred) control$quadrature$hessian <- FALSE
  sd <- .perturbSd(sd, center)
  # every start and every seed is drawn here, so set.seed() reproduces a run whatever `cores`;
  # an inner axis above 1 runs the fits in PSOCK workers, as mstrust()
  starts <- c(list(center), lapply(seq_len(fits - 1L), function(i) .perturbStart(design, center, sd)))
  seeds <- sample.int(.Machine$integer.max, fits)
  # the starts and seeds of the retries come after, so those of the first attempts stay as they were
  maxTries <- if (isTRUE(retry)) max(1L, as.integer(nTries)) else 1L
  restarts <- lapply(seq_len(fits), function(i)
    lapply(seq_len(maxTries - 1L), function(k) .perturbStart(design, center, sd)))
  reseeds <- matrix(sample.int(.Machine$integer.max, fits * (maxTries - 1L)), fits)
  split <- .splitCores(cores, "fits")
  inner <- if (!is.null(split$conditions)) .sanitizeCores(split$conditions)
  # a worker returns the fit without the parts of the design, which the parent has; a fit with a
  # variance set to 0 keeps the design without that random effect
  shared <- c("prdfn", "data", "errfn", "design")
  # the message on the derivative mode travels with the fit and is given once
  one <- function(i) {
    t0 <- proc.time()[["elapsed"]]
    suppressMessages(loadDLL(obj))
    note <- NULL
    for (a in seq_len(maxTries)) {
      set.seed(if (a == 1L) seeds[i] else reseeds[i, a - 1L])
      start <- if (a == 1L) starts[[i]] else restarts[[i]][[a - 1L]]
      fit <- tryCatch(withCallingHandlers({
        fit <- .emFit(design, start, fixed, method, control, FALSE)
        if (is.null(fit$boundary)) fit[shared] <- NULL
        fit
      }, dMod2DerivModeMessage = function(m) {
        note <<- conditionMessage(m)
        invokeRestart("muffleMessage")
      }), error = function(e) structure(conditionMessage(e), phase = e$phase %||% NA_integer_))
      if (!is.character(fit)) break
    }
    seconds <- proc.time()[["elapsed"]] - t0
    if (is.character(fit)) return(structure(fit, tries = a, phase = attr(fit, "phase"), seconds = seconds))
    fit$derivModeNote <- note
    fit$tries <- a
    fit$seconds <- seconds
    fit
  }
  runs <- .parallelLapply(which, one, cores = .sanitizeCores(min(length(which), split$outer)),
                          coresConditions = inner)
  runs <- lapply(runs, function(r) if (is.null(r)) "the worker returned no result" else r)
  ok <- !vapply(runs, is.character, TRUE)
  notes <- unique(unlist(lapply(runs[ok], `[[`, "derivModeNote")))
  for (n in notes) .derivModeMessage(sub("\n$", "", n))
  runs[ok] <- lapply(runs[ok], function(r) { r$derivModeNote <- NULL; r })
  tries <- vapply(runs, function(r) as.integer(if (is.character(r)) attr(r, "tries") %||% 1L else r$tries %||% 1L), 0L)
  runs[ok] <- lapply(runs[ok], function(r) { r$tries <- NULL; r })
  table <- data.frame(start = which,
                      value = vapply(runs, function(r) if (is.character(r)) NA_real_ else r$value, 0),
                      converged = vapply(runs, function(r) !is.character(r) && isTRUE(r$converged), TRUE),
                      iterations = vapply(runs, function(r) if (is.character(r)) NA_integer_
                                          else as.integer(r$iterations %||% NA_integer_), 0L),
                      gradient = vapply(runs, function(r) if (is.character(r) || !length(r$gradient)) NA_real_
                                        else max(abs(r$gradient)), 0),
                      tries = tries,
                      stop = vapply(runs, function(r) if (is.character(r)) "error"
                                    else as.character(r$stopReason %||% NA_character_), ""),
                      failures = vapply(runs, function(r) if (is.character(r) || !length(r$failures)) ""
                                        else paste0(names(r$failures), " (", r$failures, ")", collapse = "; "), ""),
                      error = vapply(runs, function(r) if (is.character(r)) as.character(r) else NA_character_, ""),
                      phase = vapply(runs, function(r) if (!is.character(r)) NA_integer_
                                     else as.integer(attr(r, "phase") %||% NA_integer_), 0L),
                      subset = vapply(runs, function(r) if (is.character(r) || is.null(r$burnin)) NA_character_
                                      else paste(r$burnin, collapse = ","), ""),
                      boundary = vapply(runs, function(r) if (is.character(r)) "" else paste(r$boundary, collapse = ", "), ""),
                      seconds = vapply(runs, function(r) as.numeric(if (is.character(r)) attr(r, "seconds") %||% NA
                                                                    else r$seconds), 0))
  if (method == "saem")
    table$mcGap <- vapply(runs, function(r) if (is.character(r) || is.null(r$stageTrace$mcGap)) NA_real_
                                            else utils::tail(r$stageTrace$mcGap, 1L), 0)
  estimates <- t(vapply(runs, function(r) if (is.character(r)) rep(NA_real_, length(center))
                                          else unname(r$argument[names(center)]), center))
  table <- cbind(table, `colnames<-`(matrix(estimates, nrow(table)), names(center)))
  runs[ok] <- lapply(runs[ok], function(r) { r$seconds <- NULL; r })
  if (verbose) print(table)
  if (!any(ok)) stop("msem: every fit failed; the first error: ", table$error[1], call. = FALSE)
  best <- runs[[which(ok)[which.min(table$value[ok])]]]
  if (is.null(best$boundary)) best[shared] <- list(design$prdfn, design$data, design$errfn, design)
  if (deferred) {
    suppressMessages(loadDLL(obj))
    best <- .withCores(inner %||% getOption("dMod2.cores", 1L), .addHessian(best))
    best$control$quadrature$hessian <- NULL
    if (!length(best$control$quadrature)) best$control$quadrature <- NULL
  }
  best$multistart <- table
  if (isTRUE(keepFits)) best$fits <- lapply(runs, function(r) { if (is.list(r)) r[shared] <- NULL; r })
  best
}


## The starts `which` of msem(), sorted.
.msemWhich <- function(which, fits) {
  if (is.null(which)) return(seq_len(fits))
  if (!is.numeric(which) || !length(which) || anyNA(which) || any(which != round(which)) ||
      any(which < 1 | which > fits) || anyDuplicated(which))
    stop("msem: `which` holds distinct positions among the ", fits, " starts.", call. = FALSE)
  sort(as.integer(which))
}

## The results of msem() for disjoint starts of one call joined: the best fit with the table of
## every start, by start, and the fits of every start where each part kept them.
.joinMsem <- function(parts) {
  table <- do.call(rbind, lapply(parts, `[[`, "multistart"))
  by <- order(table$start)
  best <- parts[[which.min(vapply(parts, function(p) p$value, 0))]]
  best$multistart <- `rownames<-`(table[by, , drop = FALSE], NULL)
  if (all(vapply(parts, function(p) !is.null(p$fits), NA)))
    best$fits <- unlist(lapply(parts, `[[`, "fits"), recursive = FALSE)[by]
  best
}



## A fit as `init`: the estimates of the fit as the start, the fixed values, the random effects without
## those it set to 0 at the boundary, whose etas are held at 0.
.emContinue <- function(obj, random, init, fixed) {
  if (!inherits(init, "em")) return(list(random = random, init = init, fixed = fixed))
  for (h in init$boundary) {
    design <- .emDesign(obj, random)
    b <- Filter(function(b) identical(paste("omega", b$short, b$short, sep = "_"), h), design$blocks)
    if (length(b) != 1L) next
    etas <- as.vector(design$etaNames[, b[[1]]$stems])
    fixed <- c(fixed, setNames(numeric(length(etas)), etas)[.setdiff(etas, names(fixed))])
    random <- .dropRandomTerm(random, b[[1]]$stems)
  }
  fixed <- c(fixed, init$fixed[.setdiff(names(init$fixed), names(fixed))])
  list(random = random, init = init$argument[.setdiff(names(init$argument), names(fixed))], fixed = fixed,
       modes = init$innerModes, selected = init$etaModes)
}

## One fit of `design` from `start` by `method`, with `control`; -2 log L of the data at the
## start with the random effects at 0 must be finite.
.emFit <- function(design, start, fixed, method, control, verbose, boundary = TRUE) {
  etas <- .allEtas(design)
  v <- design$objfn(pars = c(start, setNames(numeric(length(etas)), etas)), fixed = fixed, deriv = FALSE)$value
  if (!is.finite(v))
    stop("em: -2 log L of the data is not finite at the start (", format(v), "); an error model of 0 or ",
         "below at a data point gives that.", call. = FALSE)
  fit <- .emFitMethod(design, start, fixed, method, control, verbose)
  # the settings of the call, without the entries em() adds itself, so that em(control = fit$control) runs
  fit$control <- control[.setdiff(names(control), c("sparse", "modes", "selected"))]
  fit$fixed <- fixed
  if (!boundary) return(fit)
  .emBoundary(design, fit, fixed, method, control, verbose)
}

## The fit with the normal random effects of single blocks whose standard deviation ended below 0.1
## set to 0 one at a time, smallest first, where the fit without one is at most control$boundary
## worse; every refit starts from the estimates and checks the random effects of the refit again.
.emBoundary <- function(design, fit, fixed, method, control, verbose) {
  tol <- control$boundary %||% 0.1
  if (isFALSE(tol) || !is.null(design$groupings) || is.null(design$normal)) return(fit)
  single <- Filter(function(b) b$dist == "normal" && length(b$stems) == 1L, design$blocks)
  if (!length(single)) return(fit)
  par <- c(fit$argument, fixed)
  hyper <- vapply(single, function(b) paste("omega", b$short, b$short, sep = "_"), "")
  stems <- vapply(single, `[[`, "", "stems")
  free <- hyper %in% names(fit$argument)
  logsd <- par[hyper]
  small <- which(free & is.finite(logsd) & logsd < log(0.1))
  if (length(design$blocks) <= 1L || !length(small)) return(fit)
  for (k in small[order(logsd[small])]) {
    random <- .dropRandomTerm(design$randomEffects, stems[k])
    etas <- as.vector(design$etaNames[, stems[k]])
    rdesign <- .emDesign(design$objfn, random)
    rfixed <- c(fixed, setNames(numeric(length(etas)), etas))
    # a further term is tried only on an accepted reduction: dropping more cannot lower the optimum
    reduced <- tryCatch(suppressWarnings(.emFit(rdesign, fit$argument[.setdiff(names(fit$argument), hyper[k])],
                                                rfixed, method, control, verbose, boundary = FALSE)),
                        error = function(e) NULL)
    if (is.null(reduced) || !(reduced$value <= fit$value + tol)) next
    reduced <- .emBoundary(rdesign, reduced, rfixed, method, control, verbose)
    if (!(reduced$value <= fit$value + tol)) next
    reduced$boundary <- c(hyper[k], reduced$boundary)
    return(reduced)
  }
  fit
}

.emFitMethod <- function(design, start, fixed, method, control, verbose) {
  normal <- all(vapply(design$blocks, function(b) b$dist == "normal", TRUE))
  if (!length(start) && normal) {
    # nothing to estimate: FOCEI evaluates the marginal at the fixed point, a structural
    # parameter moved into the start for an outer trust without steps
    if (method != "focei")
      stop("em: every parameter is fixed; method = \"focei\" evaluates the marginal there.", call. = FALSE)
    p <- .setdiff(names(fixed), .hyperNames(design))[1]
    control$trustControl <- modifyList(control$trustControl %||% list(), list(iterlim = 0L))
    fit <- .emFitMethod(design, fixed[p], fixed[.setdiff(names(fixed), p)], method, control, verbose)
    fit$fixed <- fixed
    fit$argument <- fit$argument[0]
    fit$converged <- TRUE
    return(fit)
  }
  if (!is.null(design$groupings)) {
    if (!normal)
      stop("em: random effects over several groupings are normal.", call. = FALSE)
    units <- if (method != "focei") .nestedDesign(design)
    if (method != "focei" && is.null(units))
      stop("em: the groupings ", paste(names(design$groupings), collapse = ", "), " are not nested in one of them; ",
           "crossed groupings are fitted by method = \"focei\".", call. = FALSE)
    focei <- if (method %in% c("focei", "quadrature")) {
      joint <- Reduce(`+`, c(list(design$objfn), lapply(design$groupings, .normalPrior)))
      .fitFoceiJoint(design, joint, start, fixed, control)
    }
    if (method == "focei") return(.emResult(design, focei, method, fixed))
    fit <- .fitNormal(units, start, fixed, method, control, verbose, focei,
                      if (!is.null(focei)) .etaMatrix(units, focei$etas))
    return(.emResult(design, .nestedResult(units, fit), method, fixed))
  }
  if (any(vapply(design$blocks, function(b) b$dist != "normal", TRUE))) {
    # a given slab mean or spike, or a hyperprior, takes the sum over subsets
    general <- any(vapply(design$blocks, function(b) b$dist == "spikeSlab" &&
                            (b$mean != 0 || b$spike != 0 || !is.null(b$probPrior) || !is.null(b$tauPrior)), TRUE))
    noProcess <- !any(vapply(design$blocks, function(b) b$dist == "dirichletProcess", TRUE))
    if (general || (method == "quadrature" && noProcess)) {
      # stops where a spike at -Inf is not the rate 0
      .spikeBases(design)
      if (method == "saem") return(.emResult(design, .fitSaemSparse(design, start, fixed, control, verbose),
                                             method, fixed))
      if (!method %in% c("focei", "quadrature"))
        stop("em: spikeSlab() with `mean` or `spike` other than 0 is fitted by method = \"focei\", \"quadrature\" ",
             "or \"saem\".", call. = FALSE)
      qc <- if (method == "quadrature") control$quadrature %||% list()
      return(.emResult(design, .fitSpikeSubsets(design, start, fixed, control, verbose, quadrature = qc), method,
                       fixed))
    }
    if (method == "saem") return(.emResult(design, .fitSaemSparse(design, start, fixed, control, verbose),
                                           method, fixed))
    if (method != "focei")
      stop("em: spike-and-slab and Dirichlet-process random effects are fitted by method = \"focei\" ",
           "or \"saem\".", call. = FALSE)
    if (!is.null(control$sparseFit$phases) || !isFALSE(control$sparseFit$burnin %||% FALSE))
      stop("em: `control$sparseFit$phases` and `burnin` apply to spikeSlab() with `mean` or `spike` other than 0 ",
           "or a hyperprior, and to method = \"quadrature\".", call. = FALSE)
    return(.emResult(design, .fitSparse(design, start, fixed, control, verbose), method, fixed))
  }
  joint <- design$objfn + .normalPrior(design)
  focei <- if (method %in% c("focei", "quadrature")) .fitFocei(design, joint, start, fixed, control)
  fit <- if (method == "focei") focei else
    .fitNormal(design, start, fixed, method, control, verbose, focei, focei$etaModes)
  .emResult(design, fit, method, fixed)
}

## The fit of normal random effects by "quadrature", from the FOCEI fit `focei` with the modes `modes`,
## "laplaceEM" or "saem".
.fitNormal <- function(design, start, fixed, method, control, verbose, focei = NULL, modes = NULL)
  switch(method,
    quadrature = {
      q <- .fitQuadrature(design, focei$argument, fixed, control, verbose, etaInit = modes)
      q$trustIterations <- focei$iterations
      q
    },
    laplaceEM = .fitLaplaceEM(design, start, fixed, control, verbose),
    saem = .fitSaem(design, start, fixed, control, verbose))




## trust() for a step of an EM loop or a fit that reports `converged` and `stopReason` itself:
## the warnings of an unconverged run are muffled, others pass.
.innerTrust <- function(args) {
  if (is.null(args$phases) && is.null(args$hessianMethod)) args$hessianMethod <- "gn"
  withCallingHandlers(suppressMessages(do.call(trust, args)), warning = function(w)
    if (grepl("Fit is not converged", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning"))
}
