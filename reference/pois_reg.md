# Poisson regression for one or more count outcomes

Fit a separate log-linear mean for each column of a count matrix using a
common predictor design. With no predictors each fitted rate equals the
sample mean of its outcome at an interior solution.

## Usage

``` r
pois_reg(
  Y,
  X = NULL,
  penalties = FALSE,
  do.fit = TRUE,
  control = NULL,
  se = FALSE
)
```

## Arguments

- Y:

  Vector or matrix of observed non-negative integer counts. Each row
  represents one observation and each column a response.

- X:

  Optional predictor matrix or data frame with one row per observation.
  The design includes an intercept. Factors are expanded into contrasts.
  Supply finite observed predictors for every row.

- penalties:

  Currently `FALSE` for this estimator.

- do.fit:

  Fit the model. Set to `FALSE` to inspect its setup.

- control:

  Optional list of optimizer settings.

- se:

  Compute the covariance matrix and standard errors of the fitted
  coefficients.

## Value

A
[`latent`](https://marcosjnez.github.io/latent/reference/latent-class.md)
object. The `beta` block contains the coefficients. The `linpred` and
`lambda` blocks of `transformed_pars` contain fitted log rates and
rates.

## Details

For design row \\x_i\\ and coefficient vector \\\beta_j\\ of outcome
\\j\\, the conditional mean and variance are
\\\lambda\_{ij}=\exp(x_i^\top\beta_j)\\. The objective sums the negative
log likelihood over rows and outcomes,
\$\$\sum\_{i,j}\\\lambda\_{ij}-y\_{ij}\log(\lambda\_{ij})+\log(y\_{ij}!)\\.\$\$
Exponentiating a slope gives the ratio of expected counts for a unit
change in its predictor with the other predictors held fixed.

## See also

[`glm`](https://rdrr.io/r/stats/glm.html),
[`information.latent`](https://marcosjnez.github.io/latent/reference/information.latent.md)

## Examples

``` r
visits <- c(1, 2, 3, 3, 4, 5)
treated <- c(0, 0, 0, 1, 1, 1)
fit <- pois_reg(visits, X = data.frame(treated), se = TRUE)
exp(fit@parameters$beta)  # Baseline mean and treated-to-baseline ratio
#>             Y1
#> (Intercept)  2
#> treated      2
fit@transformed_pars$lambda
#>      Y1
#> [1,]  2
#> [2,]  2
#> [3,]  2
#> [4,]  4
#> [5,]  4
#> [6,]  4
```
