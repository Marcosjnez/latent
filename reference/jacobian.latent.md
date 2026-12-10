# Jacobian Matrix for Latent Models

Compute the dependency Jacobian among transformed parameters.

## Usage

``` r
# S3 method for class 'latent'
jacobian(x, parameters = NULL, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- parameters:

  Optional parameter specification identifying the transformed
  parameters whose Jacobian submatrix should be returned. If `NULL`, the
  complete transformed-parameter Jacobian is returned.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A sparse square matrix. Rows and columns correspond to the selected
transformed parameters, or to all transformed parameters when
`parameters = NULL`.

## Details

The complete Jacobian has one row and one column for every transformed
parameter. Its diagonal is the identity, while off-diagonal entries
describe direct and transitive dependencies induced by the sequence of
parameter transformations.

This square dependency Jacobian is intended for inspecting relationships
among transformed parameters. It differs from the conventional
delta-method Jacobian, whose columns contain only freely estimated
parameters.

For reported quantities \\z=t(\theta)\\, select the reported rows and
the free-coordinate columns to obtain \\J=\partial
z/\partial\theta^\top\\. With covariance \\V\\ for the free parameters,
\\JVJ^\top\\ is the first-order covariance of the reports.

## Examples

``` r
fit <- pois_reg(c(1, 2, 3, 2))
beta <- fit@modelInfo$param$beta[1, 1]
rate <- fit@modelInfo$trans$lambda[1, 1]
J <- jacobian(fit, parameters = c(rate, beta))
J[rate, beta]  # d exp(beta) / d beta equals the fitted mean count
#> [1] 2
```
