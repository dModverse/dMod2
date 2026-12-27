# Diagnostic plots of an alignment

`plotAligned()` shows the aligned values with their standard errors,
`plotScaled()` the measured readings mapped onto the values next to them
(a censored reading has no value and is omitted),
[`plotResiduals()`](https://dmodverse.github.io/dMod2/reference/plotResiduals.md)
the standardized residuals against the prediction.

## Usage

``` r
plotAligned(x, ...)

plotScaled(x, ...)

# S3 method for class 'alignment'
plotResiduals(parframe, ...)
```

## Arguments

- x:

  An `alignment` from
  [`align()`](https://dmodverse.github.io/dMod2/reference/align.md).

- ...:

  Ignored.

- parframe:

  An `alignment`, for
  [`plotResiduals()`](https://dmodverse.github.io/dMod2/reference/plotResiduals.md).

## Value

A ggplot.

## Examples

``` r
## Five time points on six gels, each gel with a separate scale and an additive background
set.seed(1)
d <- expand.grid(time = c("0", "10", "30", "60", "120"), gel = paste0("G", 1:6),
                 stringsAsFactors = FALSE)
truth <- c(0.02, 1, 4, 2, 0.5)[match(d$time, c("0", "10", "30", "60", "120"))]
d$value <- (rlnorm(6, 7, 0.5)[match(d$gel, unique(d$gel))] * truth + 50) * rlnorm(nrow(d), 0, 0.1)

# \donttest{
old <- options(dMod2.outdir = tempdir())
## every symbol positive, on the log scale of the predictor; one value per time point,
## one scale per gel
logs <- c("yi <- exp(yi)", "sj <- exp(sj)", "bj <- exp(bj)", "sigmaR <- exp(sigmaR)")
m <- alignmentModel(d, model = "yi * sj + bj", errmodel = "sigmaR * prediction",
                    biological = yi ~ time, scaling = sj ~ gel, error = bj + sigmaR ~ 1,
                    trafo = logs)
## a background varying between gels: a list of formulas for one role
m2 <- alignmentModel(d, model = "yi * sj + bj", errmodel = "sigmaR * prediction",
                     biological = yi ~ time, scaling = list(sj ~ gel, bj ~ 1 + (1 | gel)),
                     error = sigmaR ~ 1, trafo = logs)
m
#> alignmentModel: 30 readings, model yi * sj + bj, error sigmaR * prediction
#>   yi         biological    5 parameters, yi = exp(yi)
#>   sj         scaling       6 parameters, sj = exp(sj)
#>   bj         error         1 parameter, bj = exp(bj)
#>   sigmaR     error         1 parameter, sigmaR = exp(sigmaR)
#>   mean of yi normalized in 1 block of experiments
m2
#> alignmentModel: 30 readings, model yi * sj + bj, error sigmaR * prediction
#>   yi         biological    5 parameters, yi = exp(yi)
#>   sj         scaling       6 parameters, sj = exp(sj)
#>   bj         scaling       1 parameter, bj = exp(bj), random over gel
#>   sigmaR     error         1 parameter, sigmaR = exp(sigmaR)
#>   mean of yi normalized in 1 block of experiments
fit <- align(m, fits = 4)
fit
#> alignment: 30 readings, 5 biological values, 12 parameters
#>   restricted likelihood (REML, 2 rounds): -2 log L 389.06, AIC 413.06
#>   maximum likelihood fits, REML from the best: -2 log L 329.79 329.79 329.79 329.79
fit$aligned
#>   time symbol   estimate         se      value       sigma
#> 1    0     yi -3.2127997 0.18302237 0.04024378 0.007365512
#> 2   10     yi  0.4499769 0.05497631 1.56827596 0.086218023
#> 3   30     yi  1.7783403 0.05924187 5.92002292 0.350713229
#> 4   60     yi  1.1659908 0.05670480 3.20910085 0.181971415
#> 5  120     yi -0.1815083 0.05135481 0.83401135 0.042830490
plotAligned(fit)

options(old)
# }
```
