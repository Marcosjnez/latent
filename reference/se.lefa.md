# Standard Errors for Exploratory Factor Analysis

Standard Errors for Exploratory Factor Analysis

## Usage

``` r
# S3 method for class 'lefa'
se(x, type = NULL, parameters = NULL, digits = 4L, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Optional compatibility argument passed to
  [`se.multistep()`](https://marcosjnez.github.io/latent/reference/se.multistep.md).

- parameters:

  Optional parameter specification. By default, standard errors are
  returned for the rotated loadings, factor covariance matrices, and
  factor means.

- digits:

  Non-negative integer used to format parameter tables. If `NULL`,
  values are not rounded.

- ...:

  Additional arguments passed to
  [`se.multistep()`](https://marcosjnez.github.io/latent/reference/se.multistep.md).

- fit:

  A fitted object inheriting from class `"lefa"`.

## Value

The result of
[`se.multistep`](https://marcosjnez.github.io/latent/reference/se.multistep.md),
including the covariance matrix and standard errors of the requested
rotated parameters.

## Details

An estimated change of axes depends on the estimated input loadings. If
\\V\\ is the joint sampling covariance of the extraction and rotation
coordinates, and \\J\\ contains derivatives of the requested rotated
parameters with respect to these coordinates, the reported covariance is
\\J V J^\top\\. Its diagonal square roots are the standard errors. The
off-diagonal blocks of \\V\\ account for the dependence of the rotation
on the extraction.

## Examples

``` r
set.seed(1010)
fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
            nfactors = 2L, estimator = "uls",
            control.rotation = list(se_method = "KKT", rstarts = 1L))
head(se(fit)$se)
#> lambda_rotated[1,1] lambda_rotated[2,1] lambda_rotated[3,1] lambda_rotated[4,1] 
#>          0.08076285          0.07223683          0.07151816          0.03735424 
#> lambda_rotated[5,1] lambda_rotated[6,1] 
#>          0.02604860          0.03888498 
```
