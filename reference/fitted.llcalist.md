# Fitted Probabilities for Lists of Latent Class Models

Extract fitted prior latent class membership probabilities from an
`"llcalist"` object.

## Usage

``` r
# S3 method for class 'llcalist'
fitted(object, ...)
```

## Arguments

- object:

  An object of class `"llcalist"` containing fitted `"llca"` and/or
  `"llca_sam"` objects.

- ...:

  Additional arguments passed to the corresponding
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) methods.

## Value

A named list containing fitted latent class membership probabilities for
each model in `object`. The result has class `"fitted.llcalist"`.

## See also

[`fitted.llca`](https://marcosjnez.github.io/latent/reference/fitted.llca.md),
[`predict.llca`](https://marcosjnez.github.io/latent/reference/predict.llca.md)

## Examples

``` r
set.seed(17)
fits <- lca(gss82, nclasses = 1:2,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
#> [1] "Model nclasses=1"
#> [1] "Model nclasses=2"
lapply(fitted(fits), head, n = 2)
#> $`nclasses=1`
#>   Class1
#> 1      1
#> 2      1
#> 
#> $`nclasses=2`
#>      Class1    Class2
#> 1 0.1927546 0.8072454
#> 2 0.1927546 0.8072454
#> 
```
