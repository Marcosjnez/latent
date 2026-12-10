# Print local bivariate residual diagnostics

Prints the root mean square residual and the pairwise residual summary
table stored in an object returned by
[`lbvr()`](https://marcosjnez.github.io/latent/reference/lbvr.llca.md).

## Usage

``` r
# S3 method for class 'lbvr'
print(x, ...)
```

## Arguments

- x:

  An object of class `"lbvr"`.

- ...:

  Additional arguments passed to
  [`print.data.frame()`](https://rdrr.io/r/base/print.dataframe.html)
  when printing the residual summary table.

## Value

The input object `x`, returned invisibly.

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
print(lbvr(fit))
#> 
#> ——— Residual diagnostics ———
#> ──────────────────────────────────────────────────
#> 
#> ◆ Root Mean Square Residual (RMSR): 0.1122 
#> 
#> ◆ Bivariate Residuals (BVR) Table:
#>                  pair raw_residual statistic p_value       r
#>  UNDERSTA.vs.COOPERAT      58.4761    6.9510  0.0000  0.2717
#>  ACCURACY.vs.UNDERSTA       1.7108    0.8388  0.1909 -0.0322
#>   PURPOSE.vs.UNDERSTA       0.3847    0.4766  0.6807 -0.0193
#>  ACCURACY.vs.COOPERAT       0.4147    0.6301  0.6606 -0.0147
#>   PURPOSE.vs.ACCURACY       0.1070    0.3310  0.8985  0.0069
#>   PURPOSE.vs.COOPERAT       0.2164    0.6036  0.9294  0.0011
#>                var_types         test
#>  multinomial-multinomial Pearson chi2
#>  multinomial-multinomial Pearson chi2
#>  multinomial-multinomial Pearson chi2
#>  multinomial-multinomial Pearson chi2
#>  multinomial-multinomial Pearson chi2
#>  multinomial-multinomial Pearson chi2
#> 
```
