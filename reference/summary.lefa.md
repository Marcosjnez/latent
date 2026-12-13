# Summarize a Fitted Exploratory Factor Analysis

Summarize a Fitted Exploratory Factor Analysis

## Usage

``` r
# S3 method for class 'lefa'
summary(object, digits = 3L, fit = NULL, ...)
```

## Arguments

- object:

  A fitted object inheriting from class `"lefa"`.

- digits:

  Number of decimal places used when printing results.

- fit:

  Alias retained for compatibility. If supplied, `object` is ignored.

- ...:

  Additional arguments reserved for future summary options.

## Value

Invisibly, an object of class `"summary.lefa"` containing the
convergence information, fit indices, and rotated parameter table.

## Details

The convergence indicator and iteration count describe the rotation. Fit
indices refer to the unrotated extraction, which reproduces the same
observed covariance. Each rotated parameter with a positive standard
error has a Wald statistic equal to its estimate divided by its
propagated standard error.

## Examples

``` r
set.seed(1010)
fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
            nfactors = 2L, estimator = "uls",
            control.rotation = list(se_method = "KKT", rstarts = 1L))
report <- summary(fit)
#> latent 0.1.0 converged after 4 rotation iterations
#> 
#>   Estimator                              Unweighted least squares
#>   Rotation                               oblimin
#>   Projection                             oblq
#>   Optimization method                    newton
#>   Number of model parameters             17
#>   Number of sample statistics            21
#>   Number of observations                 301
#> 
#>   Rotation loss                          0.015
#> 
#> Model fit:
#> ----------------------------------------------------------
#>   Log-likelihood                         NA
#>   AIC                                    NA
#>   BIC                                    NA
#>   Chi-square                             0.745
#>   Degrees of freedom                     4.000
#>   P-value                                0.946
#>   CFI                                    1.000
#>   RMSEA                                  0.000
#>   SRMR                                   0.008
#> 
#> Rotated parameter estimates:
#> ----------------------------------------------------------------------------------------
#> label                                     estimate          se           z     p-value
#> ----------------------------------------------------------------------------------------
#> lambda_rotated[1,1]                         -0.547       0.081      -6.772       0.000
#> lambda_rotated[2,1]                         -0.447       0.072      -6.186       0.000
#> lambda_rotated[3,1]                         -0.762       0.072     -10.652       0.000
#> lambda_rotated[4,1]                         -0.037       0.037      -0.998       0.318
#> lambda_rotated[5,1]                          0.086       0.026       3.308       0.001
#> lambda_rotated[6,1]                         -0.084       0.039      -2.173       0.030
#> lambda_rotated[1,2]                         -0.227       0.074      -3.070       0.002
#> lambda_rotated[2,2]                         -0.048       0.069      -0.704       0.482
#> lambda_rotated[3,2]                          0.073       0.027       2.662       0.008
#> lambda_rotated[4,2]                         -0.835       0.028     -29.500       0.000
#> lambda_rotated[5,2]                         -0.896       0.026     -34.941       0.000
#> lambda_rotated[6,2]                         -0.801       0.030     -27.058       0.000
#> psi_rotated[1,1]                             1.000       0.000 947182137.838       0.000
#> psi_rotated[2,1]                             0.305       0.081       3.745       0.000
#> psi_rotated[2,2]                             1.000       0.000 6358297765.214       0.000
#> alpha_rotated[1,1]                           0.000       0.000          NA          NA
#> alpha_rotated[2,1]                           0.000       0.000          NA          NA
head(report$parameters)
#>                 label    estimate         se           z       pvalue
#> 1 lambda_rotated[1,1] -0.54694042 0.08076258  -6.7722012 1.268376e-11
#> 2 lambda_rotated[2,1] -0.44684984 0.07223686  -6.1858980 6.174993e-10
#> 3 lambda_rotated[3,1] -0.76178135 0.07151764 -10.6516571 1.712884e-26
#> 4 lambda_rotated[4,1] -0.03729721 0.03735424  -0.9984731 3.180500e-01
#> 5 lambda_rotated[5,1]  0.08617598 0.02604863   3.3082734 9.387312e-04
#> 6 lambda_rotated[6,1] -0.08448547 0.03888499  -2.1727014 2.980280e-02
```
