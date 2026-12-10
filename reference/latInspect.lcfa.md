# Inspect Fitted CFA and SEM Objects

Inspect Fitted CFA and SEM Objects

## Usage

``` r
# S3 method for class 'lcfa'
latInspect(x, what = "est", sort = TRUE, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- what:

  Character string identifying the requested component. Use `"est"` or
  `"labels"` for the model parameters, or request a block such as
  `"lambda"`, `"theta"`, `"psi"` or `"intercepts"`. Use `"implied"`,
  `"implied.means"`, `"implied.thresholds"` or `"residuals"` for model
  moments. With observed predictors, `"Gamma"` returns their direct
  coefficients on the factors and `"slopes"` returns their implied
  coefficients on the indicators, on the probit scale for ordinal ULS
  and DWLS. The implied covariance is conditional on the predictors.
  With `ordered = "yule"`, its off-diagonal entries are the fitted
  conditional Yule associations, and `"residuals"` reports observed
  minus fitted associations, probit slopes and thresholds. Implied
  intercepts refer to zero predictor values. With profiled intercepts
  (`meanstructure = FALSE`), ML reports means at the group predictor
  means and continuous ULS and DWLS report the first-stage regression
  intercepts. For conditional ULS and DWLS, `"W"` returns the diagonal
  weights named by sample statistic and `"weights"` returns the group
  weights. `"loglik"` and `"loss"` return fit components by group and
  overall. Log-likelihoods are available for likelihood estimators. Use
  `"convergence"`, `"gradient"` or `"elapsed"` for optimizer
  diagnostics. Elapsed time is in seconds.

- sort:

  Logical. Sort and orient factor-specific outputs. Defaults to TRUE.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"lcfa"`.

## Value

A parameter list, residual list, fit matrix, or estimator-specific
control component, depending on `what`.

## Details

A residual covariance is an observed covariance minus its model-implied
value. For a fitted loading matrix \\\Lambda\\, total latent covariance
\\\Phi\\ and residual covariance \\\Theta\\, the fitted value is an
entry of \\\Lambda\Phi\Lambda^\top+\Theta\\. Thus `"theta"` is a model
parameter, whereas `"residuals"` describes the mismatch between data and
model. For structural regressions, `"psi"` is the disturbance covariance
and `"latent.cov"` includes the paths between factors.

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4", se = FALSE)
latInspect(fit, "lambda", sort = FALSE)
#> $lambda
#>       visual
#> x1 1.0000000
#> x2 0.5466186
#> x3 0.7042767
#> x4 0.5401823
#> 
latInspect(fit, "theta")
#> $theta
#>           x1       x2        x3       x4
#> x1 0.5271017 0.000000 0.0000000 0.000000
#> x2 0.0000000 1.133408 0.0000000 0.000000
#> x3 0.0000000 0.000000 0.8625504 0.000000
#> x4 0.0000000 0.000000 0.0000000 1.108104
#> 
latInspect(fit, "residuals")[[1]]$covariance
#>               x1            x2            x3            x4
#> x1  1.537536e-06 -4.701441e-02 -5.542387e-03  5.579947e-02
#> x2 -4.701441e-02  1.146148e-07  1.310506e-01 -3.652778e-02
#> x3 -5.542387e-03  1.310506e-01  1.522033e-06 -1.080757e-01
#> x4  5.579947e-02 -3.652778e-02 -1.080757e-01 -6.808258e-07
```
