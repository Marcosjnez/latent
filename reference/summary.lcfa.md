# Summarize a Fitted CFA Model

Summarize a Fitted CFA Model

## Usage

``` r
# S3 method for class 'lcfa'
summary(object, digits = 3L, fit = NULL, ...)
```

## Arguments

- object:

  A fitted object inheriting from class `"lcfa"`.

- digits:

  Number of decimal places used when printing results.

- fit:

  Alias retained for backward compatibility. If supplied, `object` is
  ignored.

- ...:

  Additional arguments reserved for future summary options.

## Value

Invisibly, an object of class `"summary.lcfa"` containing the
convergence information, fit indices, and free-parameter table.

## Details

The table uses the free estimation coordinates. For a parameter estimate
\\b\\ with positive standard error \\s\\, it reports the Wald statistic
\\z=b/s\\ and two-sided normal-reference probability \\2\Phi(-\|z\|)\\.
With a Cholesky parameterization some free coordinates are factor
entries or log pivots. To inspect the resulting covariance matrices use
`latInspect(fit, "theta")` and `latInspect(fit, "psi")`.

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4")
report <- summary(fit)
#> latent 0.1.0 converged after 19 iterations
#> 
#>   Estimator                              Maximum likelihood
#>   Optimization method                    lbfgs
#>   Number of model parameters             12
#>   Number of sample statistics            14
#>   Number of observations                 301
#> 
#> Model fit:
#> ----------------------------------------------------------
#>   Log-likelihood                         -1812.314
#>   AIC                                    3648.629
#>   BIC                                    3693.114
#>   Chi-square                             11.798
#>   Degrees of freedom                     2.000
#>   P-value                                0.003
#>   CFI                                    0.935
#>   RMSEA                                  0.128
#>   SRMR                                   0.045
#> 
#> Parameter estimates:
#> ------------------------------------------------------------------------------
#> label                           estimate          se           z     p-value
#> ------------------------------------------------------------------------------
#> .p2.                               0.547       0.124       4.397       0.000
#> .p3.                               0.704       0.132       5.334       0.000
#> .p4.                               0.540       0.094       5.717       0.000
#> sqrt(.p5.)                         0.726       0.100       7.226       0.000
#> sqrt(.p6.)                         1.065       0.051      20.808       0.000
#> sqrt(.p7.)                         0.929       0.055      16.918       0.000
#> sqrt(.p8.)                         1.053       0.047      22.267       0.000
#> .p9.                               0.831       0.173       4.811       0.000
#> .p10.                              4.936       0.067      73.473       0.000
#> .p11.                              6.088       0.068      89.855       0.000
#> .p12.                              2.250       0.065      34.579       0.000
#> .p13.                              3.061       0.067      45.694       0.000
head(report$parameters)
#>        label  estimate         se         z       pvalue
#> 1       .p2. 0.5466226 0.12432085  4.396870 1.098232e-05
#> 2       .p3. 0.7042806 0.13203499  5.334045 9.604867e-08
#> 3       .p4. 0.5401833 0.09448862  5.716914 1.084760e-08
#> 4 sqrt(.p5.) 0.7260206 0.10048004  7.225521 4.991847e-13
#> 5 sqrt(.p6.) 1.0646152 0.05116313 20.808248 3.644197e-96
#> 6 sqrt(.p7.) 0.9287350 0.05489550 16.918234 3.301819e-64
```
