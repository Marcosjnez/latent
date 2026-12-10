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

For likelihood fits, let \\\ell\\ and \\\ell_s\\ be the fitted and
saturated log likelihoods. The model statistic is \\2(\ell_s-\ell)\\.
The information criteria are \\-2\ell+2k\\ and \\-2\ell+k\log N\\, with
parameter count \\k\\ and total sample size \\N\\. With least squares
the reported chi-square uses twice the sample size times the fitted
discrepancy. CFI compares excess discrepancy above the model degrees of
freedom to that of the independence model. RMSEA expresses excess
discrepancy per degree of freedom on a sample-size-adjusted scale. SRMR
takes the square root of the mean squared standardized covariance
residual, using one triangle including the diagonal.

For conditional ML, AIC and BIC count the unrestricted response
intercepts even when they are profiled out with `meanstructure = FALSE`.
The reported `npar` counts the parameters estimated by the optimizer.
SRMR summarizes residual covariance discrepancies, standardized by the
saturated conditional response variances. Conditional ULS and DWLS
report the unadjusted test statistic. The independence model estimates
the response regressions and fixes the off-diagonal residual covariances
to zero.

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4", se = FALSE)
getfit(fit)[c("chisq", "dof", "rmsea", "srmr")]
#>  chisq    dof  rmsea   srmr 
#> 11.798  2.000  0.128  0.045 
```
