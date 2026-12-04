# Fit Indices for CFA Models

Fit Indices for CFA Models

## Usage

``` r
# S3 method for class 'lcfa'
getfit(x, digits = 3L, fit_matrix = NULL, ..., model = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- digits:

  Number of decimal places used in the returned values.

- fit_matrix:

  Optional precomputed internal fit matrix. This argument is used by
  package post-processing methods to avoid refitting the direct-FIML
  saturated model more than once.

- ...:

  Additional arguments to the generic.

- model:

  A fitted object inheriting from class `"lcfa"`.

## Value

A named numeric vector containing model dimensions and available fit
statistics.

## Details

For conditional ML, AIC and BIC count the unrestricted response
intercepts even when they are profiled out with `meanstructure = FALSE`.
The reported `npar` counts the parameters estimated by the optimizer.
SRMR summarizes residual covariance discrepancies, standardized by the
saturated conditional response variances. Conditional ULS and DWLS
report the unadjusted test statistic. The independence model estimates
the response regressions and fixes the off-diagonal residual covariances
to zero.
