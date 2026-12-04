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
  coefficients on the indicators. The implied covariance is conditional
  on the predictors. Implied means refer to zero predictor values with
  `meanstructure = TRUE`, and to the group predictor means when the
  intercepts are profiled with `meanstructure = FALSE`. `"loglik"` and
  `"loss"` return fit components by group and overall. Log-likelihoods
  are available for likelihood estimators. Use `"convergence"`,
  `"gradient"` or `"elapsed"` for optimizer diagnostics. Elapsed time is
  in seconds.

- sort:

  Logical. Sort and orient factor-specific outputs. Defaults to TRUE.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"lcfa"`.

## Value

A parameter list, residual list, fit matrix, or estimator-specific
control component, depending on `what`.
