# Local bivariate residuals for a collection of latent class models

Applies
[`lbvr()`](https://marcosjnez.github.io/latent/reference/lbvr.llca.md)
to every fitted `"llca"` object contained in an object of class
`"llcalist"`. Model names are preserved. Unnamed models are labelled
according to their number of latent classes.

## Usage

``` r
# S3 method for class 'llcalist'
lbvr(x, digits = 4L, ...)
```

## Arguments

- x:

  An object of class `"llcalist"` containing fitted `"llca"` models.

- digits:

  A non-negative integer indicating the number of decimal places used to
  round the returned diagnostics. The default is `4L`.

- ...:

  Additional arguments passed to the
  [`lbvr.llca()`](https://marcosjnez.github.io/latent/reference/lbvr.llca.md)
  method.

## Value

A named list containing one object of class `"lbvr"` for each fitted
model. The returned list has class `"lbvr.llcalist"`.

## Examples

``` r
set.seed(17)
fits <- lca(gss82, nclasses = 1:2,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
#> [1] "Model nclasses=1"
#> [1] "Model nclasses=2"
residuals <- lbvr(fits)
lapply(residuals, function(x) x$rmsr)
#> $`nclasses=1`
#> [1] 0.1867
#> 
#> $`nclasses=2`
#> [1] 0.1122
#> 
```
