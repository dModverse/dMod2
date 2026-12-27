# Confidence Intervals from Profiles

Computes confidence intervals from profile likelihoods. If a profile
does not reach the threshold, the last part is extrapolated linearly.

## Usage

``` r
# S3 method for class 'parframe'
confint(
  object,
  parm = NULL,
  level = 0.95,
  ...,
  val.column = "data",
  method = c("chisq", "F"),
  n = NULL,
  p = NULL
)
```

## Arguments

- object:

  A `parframe` returned by
  [profile()](https://dmodverse.github.io/dMod2/reference/profile.md).

- parm:

  Names of the parameters for which intervals are computed. Default
  `NULL`, all profiled parameters.

- level:

  The confidence level. Default `0.95`.

- ...:

  Not used.

- val.column:

  Column of the profile the threshold applies to, for example `"value"`
  or `"data"`. Default `"data"`, or `"value"` for a profile without a
  `data` column.

- method:

  Calibration of the threshold, `"chisq"` (default) or `"F"`, see
  [`profileThreshold()`](https://dmodverse.github.io/dMod2/reference/profileThreshold.md).

- n:

  number of data points. Only for `method = "F"`.

- p:

  number of estimated mean parameters, that is without the error-model
  parameters. Only for `method = "F"`. With non-identifiable directions,
  the effective number returned by
  [remlLeverage](https://dmodverse.github.io/dMod2/reference/remlLeverage.md)
  is to be used.

## Value

A data frame with one row per parameter and columns `name`, `value` (the
value at the optimum), `lower` and `upper`. A bound is `NA` or infinite
if the profile on that side is too short or does not increase toward the
threshold.

## See also

[profile()](https://dmodverse.github.io/dMod2/reference/profile.md),
[`profileThreshold()`](https://dmodverse.github.io/dMod2/reference/profileThreshold.md)
