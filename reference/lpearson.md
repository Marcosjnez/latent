# Pearson Covariance or Correlation Matrix

Estimate a covariance or correlation matrix and its asymptotic
covariance matrix from continuous data.

## Usage

``` r
lpearson(data, model = NULL, std.ov = FALSE,
         VCOV = "standard", likelihood = "normal",
         missing = "pairwise.complete.obs", se = TRUE,
         do.fit = TRUE,
         message = FALSE, control = NULL, ...)
```

## Arguments

- data:

  A data frame or matrix containing numeric observed variables.

- model:

  Optional model specification reserved for internal model setup.

- std.ov:

  Logical. If `TRUE`, the observed variables are standardized before the
  sample matrix is returned, so the off-diagonal elements represent
  correlations rather than covariances.

- VCOV:

  Character string selecting the variance-covariance estimator.
  Available options are `"standard"` and `"robust"`.

- likelihood:

  Character string controlling the covariance denominator. Use
  `"normal"` for the maximum-likelihood denominator \\N\\ and
  `"wishart"` for the usual sample-covariance denominator \\N-1\\.

- missing:

  Character string passed to
  [`stats::cov()`](https://rdrr.io/r/stats/cor.html) to control the
  handling of missing values. `"fiml"` is treated as
  `"pairwise.complete.obs"` because FIML is handled at the CFA level.

- se:

  Logical. Compute and store the covariance matrix of the sample
  covariance/correlation estimates. With `FALSE`, the object is retained
  only as a fixed computational statistic.

- do.fit:

  Logical. If `FALSE`, return the prepared but unfitted `"latent"`
  object.

- message:

  Logical. Print progress messages during estimation.

- control:

  Optional list of internal controls. Custom starting values can be
  supplied through `control$start`.

- ...:

  Additional arguments reserved for future extensions.

## Value

An S4 object of class `"latent"`. The object contains the processed data
in `dataList`, the parameter and optimization structures in `modelInfo`,
the direct estimates in `Optim`, their sampling covariance in
`uncertainty`, and the estimated parameter structures in `parameters`
and `transformed_pars`.

## Details

For a complete sample of size \\n\>1\\, let \\X_c\\ contain the data
centered by column. The covariance estimates are \$\$S\_{\rm
normal}=X_c^\top X_c/n,\qquad S\_{\rm wishart}=X_c^\top X_c/(n-1).\$\$
With pairwise deletion, each covariance uses the means and sample size
from the rows observed on that pair. Complete-case deletion instead uses
one common set of rows. A single input row is treated as an uncentered
outer product with zero sampling uncertainty.

For ordinary Pearson correlations use `std.ov = TRUE` and
`likelihood = "wishart"`. The covariance entries are divided by the
observed marginal standard deviations. With complete data, the
`"normal"` convention also multiplies the standardized entries by
\\(n-1)/n\\. With pairwise missing data the same multiplier uses the
respective pair's sample size. Only off-diagonal entries are free on the
standardized scale.

Under multivariate normality the large-sample covariance of
complete-data covariance estimates \\S\_{ij}\\ and \\S\_{kl}\\ is
estimated by \\(S\_{ik}S\_{jl}+S\_{il}S\_{jk})/n\\. With pairwise
missing data the divisor is adjusted for how many rows the pairs share.
The correlation calculation also accounts for the estimated marginal
variances. `VCOV = "robust"` uses the empirical variation of
observation-level cross-products, allowing the fourth moments to differ
from normal theory.

## See also

[`lmean`](https://marcosjnez.github.io/latent/reference/lmean.md),
[`lmvnorm`](https://marcosjnez.github.io/latent/reference/lmvnorm.md),
[`lpoly`](https://marcosjnez.github.io/latent/reference/lpoly.md)

## Examples

``` r
X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
fit <- lpearson(X, likelihood = "wishart")
fit@transformed_pars$S
#>           x1        x2        x3
#> x1 1.3628977 0.4087292 0.5818323
#> x2 0.4087292 1.3863898 0.4525675
#> x3 0.5818323 0.4525675 1.2791144
all.equal(unname(fit@transformed_pars$S), unname(cov(X)))
#> [1] TRUE

fit_cor <- lpearson(X, std.ov = TRUE, likelihood = "wishart", VCOV = "robust")
fit_cor@transformed_pars$S
#>           x1        x2       x3
#> x1 1.0000000 0.2973455 0.440668
#> x2 0.2973455 1.0000000 0.339849
#> x3 0.4406680 0.3398490 1.000000
fit_cor@uncertainty$se
#>     S[2,1]     S[3,1]     S[3,2] 
#> 0.05441461 0.04541532 0.05404764 
```
