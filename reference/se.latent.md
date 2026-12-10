# Standard Errors for Latent Objects

Standard Errors for Latent Objects

## Usage

``` r
# S3 method for class 'latent'
se(x, type = "information", parameters = NULL, digits = 4L, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Character string selecting `"information"` or `"robust"` covariance
  estimation.

- parameters:

  Optional parameter specification.

- digits:

  Non-negative integer used to format parameter tables, or `NULL` to
  avoid rounding.

- ...:

  Additional arguments.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A list containing parameter tables, standard errors, covariance
matrices, and derivative information.

## Details

If \\V\\ is the covariance of the requested estimates, the standard
error of estimate \\j\\ is \\\sqrt{V\_{jj}}\\. For transformed estimates
the covariance is first propagated through their Jacobian. Rounding with
`digits` affects the tables. The numeric covariance retains its
precision. Model-specific methods handle uncertainty carried from
earlier fits and return the associated cross-stage matrices.

## Examples

``` r
fit <- pois_reg(c(1, 2, 3, 2))
uncertainty <- se(fit)
uncertainty$se
#> beta[1,1] 
#> 0.3535534 
sqrt(diag(uncertainty$vcov))
#> beta[1,1] 
#> 0.3535534 
```
