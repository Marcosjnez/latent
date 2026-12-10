# Fit Indices for Exploratory Factor Analysis

Fit Indices for Exploratory Factor Analysis

## Usage

``` r
# S3 method for class 'lefa'
getfit(x, digits = 3L, fit_matrix = NULL, ..., model = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- digits:

  Number of decimal places used in the returned values.

- fit_matrix:

  Optional precomputed internal fit matrix passed to
  [`getfit.lcfa()`](https://marcosjnez.github.io/latent/reference/getfit.lcfa.md).

- ...:

  Additional arguments to the generic.

- model:

  A fitted object inheriting from class `"lefa"`.

## Value

A named numeric vector containing model dimensions and fit statistics
from the unrotated model. Rotation does not change model fit.

## Details

The change of factor axes preserves the common covariance
\\\Lambda\Phi\Lambda^\top\\. Consequently the discrepancy computed from
the observed and fitted moments is unchanged. To compare the extraction
of different numbers of factors use
[`getfit()`](https://marcosjnez.github.io/latent/reference/getfit.llca.md).
For the value of the rotation criterion itself use
`latInspect(fit, "rotation.loss")`.

## Examples

``` r
set.seed(1)
items <- HolzingerSwineford1939[paste0("x", 1:6)]
fit <- lefa(data = items, nfactors = 2L, se = FALSE)
getfit(fit)[c("chisq", "dof", "srmr")]
#> chisq   dof  srmr 
#> 2.109 4.000 0.008 
getfit(latInspect(fit, "efa"))[c("chisq", "dof", "srmr")]
#> chisq   dof  srmr 
#> 2.109 4.000 0.008 
```
