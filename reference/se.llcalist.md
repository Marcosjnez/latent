# Standard errors for a collection of latent class models

Applies
[`se()`](https://marcosjnez.github.io/latent/reference/se.latent.md) to
every fitted model in an `"llcalist"` object.

## Usage

``` r
# S3 method for class 'llcalist'
se(x, type = "information", parameters = NULL, digits = 4L, ..., model = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Character string indicating the standard-error estimator. See
  [`se.latent`](https://marcosjnez.github.io/latent/reference/se.latent.md).

- parameters:

  Optional parameter specification passed to each model.

- digits:

  Non-negative integer indicating the number of decimal places used in
  the formatted tables, or `NULL` to avoid rounding.

- ...:

  Additional arguments passed to the individual
  [`se()`](https://marcosjnez.github.io/latent/reference/se.latent.md)
  methods.

- model:

  An object of class `"llcalist"` containing fitted `"llca"` objects.

## Value

A named list with one standard-error result per fitted model and class
`"se.llcalist"`.

## Details

Existing names are preserved. Consequently, class-enumeration results
retain names such as `"nclasses=2"`, whereas multiple-step models retain
names such as `"measurement"` and `"structural"`. Unnamed elements are
labelled according to their number of latent classes.

## Examples

``` r
set.seed(18)
fits <- lca(data = values, nclasses = 1:2, multinomial = names(values),
            control = list(rstarts = 1L, cores = 1L))
#> [1] "Model nclasses=1"
#> [1] "Model nclasses=2"
results <- se(fits)
lapply(results, function(model) head(model$se))
#> $`nclasses=1`
#>  beta[1,1]     A[1,1]     A[2,1]     A[3,1]     A[4,1]     B[1,1] 
#> 0.00000000 0.02756898 0.02756898 0.00000000 0.16715507 0.03394221 
#> 
#> $`nclasses=2`
#> beta[1,1] beta[1,2]    A[1,1]    A[2,1]    A[3,1]    A[4,1] 
#> 0.0000000 0.2671209 0.0247530 0.0247530 0.0000000 1.7859657 
#> 
```
