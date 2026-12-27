# Hessian Matrix for Latent Models

The Hessian is computed with respect to the freely estimated parameters
on their optimization scale. Transformed parameters are therefore not
included as separate rows or columns.

## Usage

``` r
# S3 method for class 'latent'
hessian(x, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A symmetric numeric matrix with one row and one column for each freely
estimated parameter. Row and column names correspond to
`fit@modelInfo$parameters_labels`.

## Details

Compute the Hessian matrix of the objective function evaluated at the
parameter estimates of a fitted `"latent"` object.

The Hessian is evaluated at the parameter estimates stored in
`fit@Optim`. For models estimated by an alternative optimization
criterion, such as expectation-maximization, the estimator stored after
fitting determines the objective whose derivatives are evaluated.

[`information.latent`](https://marcosjnez.github.io/latent/reference/information.latent.md)
uses likelihood curvature to calculate model-based covariance when that
inference method applies.

If the free coordinates are \\\theta\\ and the fitted loss is \\F\\, an
entry is \\H\_{ab}=\partial^2F/(\partial\theta_a\\\partial\theta_b)\\. A
column gives the change in the gradient when one coordinate varies. With
a likelihood discrepancy, use
[`information.latent`](https://marcosjnez.github.io/latent/reference/information.latent.md)
for curvature on the sampling-information scale.

## See also

[`hessian`](https://marcosjnez.github.io/latent/reference/hessian.md),
[`vcov.latent`](https://marcosjnez.github.io/latent/reference/vcov.latent.md),
[`jacobian.latent`](https://marcosjnez.github.io/latent/reference/jacobian.latent.md)

## Examples

``` r
fit <- pois_reg(c(1, 2, 3, 2))
H <- hessian(fit)
u <- 0.1
get_dgrad <- utils::getFromNamespace("get_dgrad", "latent")
c(matrix_product = drop(H %*% u), directional = drop(get_dgrad(fit, u)$dg))
#> matrix_product.beta[1,1]              directional 
#>                      0.8                      0.8 
```
