# Robust Variance-Covariance Matrix for Latent Models

Compute or retrieve the robust variance-covariance matrix of the freely
estimated parameters of a fitted latent-variable model.

## Usage

``` r
# S3 method for class 'latent'
robust(x, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A list containing the Hessian when available, the empirical score
covariance when available, the variance-covariance matrix, standard
errors, and covariance-method metadata.

## Details

Deterministic multistep models use the same propagated covariance for
[`information()`](https://marcosjnez.github.io/latent/reference/information.latent.md)
and `robust()` because the covariance method of every preceding
statistic is fixed when the multistep model is fitted.

Pearson covariance and correlation estimators compute their robust
covariance directly from the observed data. Other latent models reuse a
stored robust covariance when one is available. If no robust covariance
has been defined, the information covariance is returned with a warning.

Direct robust likelihood scores are not yet available for ordinary
`"lcfa"` likelihood models. For conditional ULS and DWLS, `robust()` and
[`information()`](https://marcosjnez.github.io/latent/reference/information.latent.md)
both use the joint sampling covariance of the moments supplied to the
estimator.

In a score-based sandwich calculation, \\P\\ is the inverse derivative
of the estimating gradient, and \\B\\ estimates its sampling covariance
on the same scale. Then \\V=PBP^\top\\. For sample correlations the
Pearson method obtains the covariance directly from the joint variation
of the observed moments.

## Examples

``` r
fit <- lpearson(data = iris[1:3], VCOV = "robust")
robust(fit)$se
#>     S[1,1]     S[2,1]     S[3,1]     S[2,2]     S[3,2]     S[3,3] 
#> 0.06642093 0.02596362 0.10880331 0.02275524 0.05997410 0.19650374 
```
