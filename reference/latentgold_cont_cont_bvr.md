# LatentGold-style residual for two continuous indicators

Computes the score-based raw bivariate residual used by
[`lbvr()`](https://marcosjnez.github.io/latent/reference/lbvr.llca.md)
for a pair of continuous indicators. The fitted model is recreated with
the selected residual dependency while all previously estimated
parameters remain fixed.

## Usage

``` r
latentgold_cont_cont_bvr(fit, v1, v2)
```

## Arguments

- fit:

  A fitted object of class `"llca"`.

- v1:

  Character string naming the first continuous indicator.

- v2:

  Character string naming the second continuous indicator.

## Value

A list with components `resid`, `pval`, `score_stat`, and `df`.

## Details

Let \\g\\ and \\H\\ be the gradient and Hessian in the added covariance
coordinates, evaluated with these coordinates set to zero. The score
statistic is \\g^\top H^{-1}g\\. The raw residual divides this statistic
by the number of added coordinates. The p-value uses a chi-squared
reference distribution with that many degrees of freedom.

## Examples

``` r
fit <- lca(iris, nclasses = 1L, gaussian = c("Sepal.Length", "Sepal.Width"),
           penalties = FALSE, control = list(rstarts = 1L, cores = 1L))
bvr <- utils::getFromNamespace("latentgold_cont_cont_bvr", "latent")
bvr(fit, "Sepal.Length", "Sepal.Width")
#> $resid
#> [1] 2.073398
#> 
#> $pval
#> [1] 0.1498872
#> 
#> $score_stat
#> [1] 2.073398
#> 
#> $df
#> [1] 1
#> 
```
