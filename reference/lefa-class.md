# Exploratory Factor Analysis Class

The `"lefa"` class stores a rotated exploratory factor analysis and
inherits the deterministic multistep covariance machinery. The unrotated
`lcfa` model is retained in the `extra` slot. The rotated loading matrix
and factor covariance reproduce the common covariance from that model.
Use `latInspect(fit, "lambda")` for rotated loadings and
`latInspect(fit, "efa")` for the fitted extraction object.
[`lefa`](https://marcosjnez.github.io/latent/reference/lefa.md)
illustrates both stages and
[`se.lefa`](https://marcosjnez.github.io/latent/reference/se.lefa.md)
describes uncertainty in the rotated parameters.

## Examples

``` r
set.seed(1)
fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
            nfactors = 2L, se = FALSE)
methods::is(fit, "lefa")
#> [1] TRUE
methods::is(latInspect(fit, "efa"), "lcfa")
#> [1] TRUE
```
