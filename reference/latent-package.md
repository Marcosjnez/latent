# Measurement models for discrete and continuous latent variables

A latent variable explains associations among observed responses. In a
latent class model it indexes a finite set of response distributions. In
a factor model it is continuous and its loadings describe how the
observed variables covary. The fitting functions share methods for
inspecting estimates, model fit and uncertainty.

## Choosing a model

- [`lca`](https://marcosjnez.github.io/latent/reference/lca.md) fits
  latent class and profile models. For an independent observation, the
  likelihood is \\p(y)=\sum\_{k=1}^K \pi_k p(y\mid Z=k)\\. Class
  probabilities sum to one. Supply `id` and `time` for a hidden Markov
  model, where latent states are connected by transition probabilities.
  The `transition` formula can make these probabilities depend on
  predictors.

- [`lcfa`](https://marcosjnez.github.io/latent/reference/lcfa.md) fits a
  specified factor model. With loading matrix \\\Lambda\\, factor
  covariance \\\Phi\\ and residual covariance \\\Theta\\, the implied
  observed covariance is \\\Lambda\Phi\Lambda^\top+\Theta\\.
  [`lefa`](https://marcosjnez.github.io/latent/reference/lefa.md)
  estimates an exploratory loading pattern and
  [`lrotate`](https://marcosjnez.github.io/latent/reference/lrotate.md)
  rotates a solution. Use
  [`latscores`](https://marcosjnez.github.io/latent/reference/latscores.md)
  to predict individual factor scores from a fitted model.

- [`lmean`](https://marcosjnez.github.io/latent/reference/lmean.md),
  [`lpearson`](https://marcosjnez.github.io/latent/reference/lpearson.md)
  and
  [`lmvnorm`](https://marcosjnez.github.io/latent/reference/lmvnorm.md)
  estimate means, Pearson moments and Gaussian means and covariances.
  [`lpoly`](https://marcosjnez.github.io/latent/reference/lpoly.md)
  estimates ordinal thresholds and polychoric correlations.
  [`lyule`](https://marcosjnez.github.io/latent/reference/lyule.md)
  estimates associations between binary indicators.
  [`pois_reg`](https://marcosjnez.github.io/latent/reference/pois_reg.md)
  fits log-linear models for counts.

## Reading a fit

Use
[`latInspect`](https://marcosjnez.github.io/latent/reference/latInspect.md)
for fitted model quantities and
[`getfit`](https://marcosjnez.github.io/latent/reference/getfit.llca.md)
for fit statistics available for the model. The
[`vcov`](https://rdrr.io/r/stats/vcov.html) and
[`se`](https://marcosjnez.github.io/latent/reference/se.latent.md)
methods give sampling uncertainty. The
[`jacobian`](https://marcosjnez.github.io/latent/reference/jacobian.md)
method relates transformed quantities to their inputs, and
[`hessian`](https://marcosjnez.github.io/latent/reference/hessian.md)
describes the curvature of the fitted objective. For uncertainty carried
between fits, see
[`se.multistep`](https://marcosjnez.github.io/latent/reference/se.multistep.md)
and
[`se.multistage`](https://marcosjnez.github.io/latent/reference/se.multistage.md).

## See also

Useful links:

- <https://github.com/Marcosjnez/latent>

- <https://marcosjnez.github.io/latent/>

- Report bugs at <https://github.com/Marcosjnez/latent/issues>

## Author

**Maintainer**: Marcos Jiménez <m.j.jimenezhenriquez@vu.nl>

Authors:

- Marcos Jiménez <m.j.jimenezhenriquez@vu.nl>

- Mauricio Garnier-Villarreal <m.garniervillarreal@vu.nl>

- Vithor R. Franco <vithorfranco@gmail.com>

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4")
latInspect(fit, "lambda")
#> $lambda
#>       visual
#> x1 1.0000000
#> x2 0.5466195
#> x3 0.7042783
#> x4 0.5401830
#> 
latInspect(fit, "parameter_table")
#> $lambda
#>    visual           
#> x1 "1 (0)"          
#> x2 "0.5466 (0.1243)"
#> x3 "0.7043 (0.132)" 
#> x4 "0.5402 (0.0945)"
#> 
#> $alpha
#>        intrcp 
#> visual "0 (0)"
#> 
#> $theta
#>    x1                x2                x3               x4               
#> x1 "0.5271 (0.1459)" "0 (0)"           "0 (0)"          "0 (0)"          
#> x2 "0 (0)"           "1.1334 (0.1089)" "0 (0)"          "0 (0)"          
#> x3 "0 (0)"           "0 (0)"           "0.8626 (0.102)" "0 (0)"          
#> x4 "0 (0)"           "0 (0)"           "0 (0)"          "1.1081 (0.0995)"
#> 
#> $psi
#>        visual           
#> visual "0.8313 (0.1728)"
#> 
#> $nu
#>    intrcp           
#> x1 "4.9358 (0.0672)"
#> x2 "6.088 (0.0678)" 
#> x3 "2.2504 (0.0651)"
#> x4 "3.0609 (0.067)" 
#> 
```
