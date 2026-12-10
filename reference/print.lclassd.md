# Print Method for Latent Class Diagnostics

Print Method for Latent Class Diagnostics

## Usage

``` r
# S3 method for class 'lclassd'
print(x, ...)
```

## Arguments

- x:

  An object of class `"lclassd"` returned by
  [`lclass_diag()`](https://marcosjnez.github.io/latent/reference/lclass_diag.md).

- ...:

  Additional arguments passed to `print.default` or `print.data.frame`.

## Value

Prints the selected diagnostics and returns `x` invisibly.

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
print(lclass_diag(fit, type = c("Entropy", "AvePP")))
#> 
#> ——— Latent Class Classification Diagnostics ———
#> ──────────────────────────────────────────────────
#> 
#> ◆ Entropy R²:
#>    0.5792 
#> 
#> ◆ Average posterior probabilities (AvePP) by true class:
#>           Mean     SD Median    Min    Max
#> Class 1 0.9492 0.0699 0.9957 0.5755 0.9984
#> Class 2 0.8125 0.1316 0.8458 0.5249 0.9840
#> 
```
