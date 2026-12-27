# Likelihood and prior

Without a prior, the parameters \\\theta\\ are estimated by maximum
likelihood: the estimate maximizes the likelihood \\L(\theta)\\, the
probability density of the observed data as a function of \\\theta\\.
Equivalently, it minimizes \\-2 \log L\\, minus twice the log-likelihood
(1). With a prior, a probability density \\\pi(\theta)\\ of the
parameters before the data ([Prior](#prior)), \\-2 \log\\ of the
posterior is minimized up to a constant, and the minimum is the maximum
a posteriori estimate [\[1\]](#ref-kaschek2019dmod). The minimized
quantity, \\-2 \log L\\ or \\-2 \log\\ of the posterior, is denoted the
objective function \\\ell(\theta)\\ in the methods articles. In dMod2 it
is an `objfn`, a function object that returns value, gradient and
Hessian. Guide: [Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.html#likelihood-and-prior);
derivatives: [Sensitivities and
Hessians](https://dmodverse.github.io/dMod2/articles/methods-sensitivities.md).

## Data term

[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md)
computes twice the negative log-likelihood of independent Gaussian
errors for data \\y_j\\, predictions \\g_j(\theta)\\ and standard
deviations \\\sigma_j(\theta)\\. The predictions are the model values of
the observables at the measurement times, computed by the chain `g*x*p`
([Setting up
models](https://dmodverse.github.io/dMod2/articles/guide-model.md)):

\\-2 \log L(\theta) = \sum_j \left( \frac{(y_j -
g_j(\theta))^2}{\sigma_j(\theta)^2} + \log \sigma_j(\theta)^2 \right) +
\text{const}. \tag{1}\\

The term \\\log \sigma_j^2\\ is constant for given \\\sigma_j\\ and
bounds an estimated \\\sigma_j\\: with increasing \\\sigma_j\\, the
first term of (1) decreases and the second increases.

## Error model

The standard deviation \\\sigma_j\\ is read from the data column `sigma`
where specified and is otherwise computed by the error model \\\sigma =
e(g, \theta)\\, a function of prediction and parameters. The error model
is an `obsfn`, a function object from
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md) that maps
states to observables or, here, to standard deviations. The parameters
of \\\theta\\ that enter \\e\\ are the error parameters; they are
estimated from (1) jointly with the model parameters. A constant
\\\sigma\\ on a log-scale observable \\y = \log(s\\ x + o)\\ is a
relative error, a standard deviation proportional to the value: to first
order, \\\sigma\\ in \\\log z\\ is \\\sigma z\\ in \\z\\.

## Prior

[`constraintL2()`](https://dmodverse.github.io/dMod2/reference/constraintL2.md)
adds a Gaussian prior with means \\\mu_k\\ and standard deviations
\\s_k\\,

\\-2 \log \pi(\theta) = \sum_k \left( \left( \frac{\theta_k -
\mu_k}{s_k} \right)^2 + \log s_k^2 \right) + \text{const}, \tag{2}\\

which is added to the data term by `+`. The term \\\log s_k^2\\ is
included only where \\s_k\\ is a parameter. It limits the growth of an
estimated \\s_k\\, but (2) then has no minimum: for \\\theta_k = \mu_k\\
and \\s_k \to 0\\ it decreases without limit. An estimated \\s_k\\
therefore requires a lower bound. On the log scale, a prior that is much
wider than the range determined by the data does not displace determined
parameters and confines undetermined ones to finite values, so that the
minimum exists without bounds. A determined parameter has a profile
likelihood with a confidence interval of finite length
([Profiles](https://dmodverse.github.io/dMod2/articles/methods-profiles.md));
an undetermined parameter diverges to \\\pm\infty\\ at almost constant
\\-2 \log L\\. The Hessian of (2) is \\2/s_k^2\\ on the diagonal.

## Further terms

- [`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md):
  confines the steady state of a
  [`Pimpl()`](https://dmodverse.github.io/dMod2/reference/Pimpl.md) to
  the stable region ([Steady
  states](https://dmodverse.github.io/dMod2/articles/methods-steady-states.html#stability)).
- [`datapointL2()`](https://dmodverse.github.io/dMod2/reference/datapointL2.md):
  a data point whose value is a parameter, for validation profiles,
  profiles over the value of a hypothetical data point that give a
  confidence interval of a prediction
  [\[2\]](#ref-kreutz2012likelihood).

Each term is an `objfn`; a sum retains the individual terms as
attributes, so that profiles and likelihood ratios can be evaluated on
the data term alone.

Reference:
[`normL2()`](https://dmodverse.github.io/dMod2/reference/normL2.md),
[`constraintL2()`](https://dmodverse.github.io/dMod2/reference/constraintL2.md),
[`datapointL2()`](https://dmodverse.github.io/dMod2/reference/datapointL2.md),
[`constraintStability()`](https://dmodverse.github.io/dMod2/reference/constraintStability.md),
[`Y()`](https://dmodverse.github.io/dMod2/reference/Y.md)

## References

\[1\]

D. Kaschek, W. Mader, M. Fehling-Kaschek, M. Rosenblatt, and J. Timmer,
“Dynamic modeling, parameter estimation, and uncertainty analysis in R,”
*Journal of Statistical Software*, vol. 88, no. 10, pp. 1–32, 2019, doi:
[10.18637/jss.v088.i10](https://doi.org/10.18637/jss.v088.i10).

\[2\]

C. Kreutz, A. Raue, and J. Timmer, “Likelihood based observability
analysis and confidence intervals for predictions of dynamic models,”
*BMC Systems Biology*, vol. 6, no. 1, p. 120, 2012, doi:
[10.1186/1752-0509-6-120](https://doi.org/10.1186/1752-0509-6-120).
