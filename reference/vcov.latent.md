# Variance-Covariance Matrix for Latent Objects

Variance-Covariance Matrix for Latent Objects

## Usage

``` r
# S3 method for class 'latent'
vcov(object, v, parameters = NULL, ..., fit = object)
```

## Arguments

- object:

  Fitted model or collection of fitted models passed to the method.

- v:

  Variance-covariance matrix of the freely estimated, untransformed
  parameters, in the original fitting coordinates. Omit `v` to obtain
  the fitted covariance matrix directly.

- parameters:

  Optional parameter specification identifying the parameters or
  transformed parameters to return. Without `v`, the default is the
  reported parameter set. With `v`, the default is the native order of
  the freely estimated parameters.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

The covariance matrix when `v` is omitted. With a supplied `v`, a list
containing the selected covariance matrix and standard errors.

## Details

Transformation covariances are propagated incrementally in C++ using
each transformation's local derivatives. Use
[`jacobian.latent()`](https://marcosjnez.github.io/latent/reference/jacobian.latent.md)
to request the cumulative dependency Jacobian.

For a local transformation \\z=t(x)\\, let \\J\\ map changes in \\x\\ to
changes in \\z\\. The new covariance is \\V_z=J V_x J^\top\\. Its
covariance with an earlier quantity \\a\\ is \\J\\\mathrm{Cov}(x,a)\\.
Carrying these cross-covariances matters when derived quantities share
inputs.

## Examples

``` r
y <- c(1, 2, 3, 2)
fit <- pois_reg(y, se = TRUE)
rate <- fit@modelInfo$trans$lambda[1, 1]
vcov(fit)  # Covariance on the stored coefficient scale
#>           beta[1,1]
#> beta[1,1]     0.125
vcov(fit, v = vcov(fit), parameters = rate)$se
#> lambda[1,1] 
#>   0.7071068 
sqrt(mean(y) / length(y))  # Standard error on the mean-count scale
#> [1] 0.7071068
```
