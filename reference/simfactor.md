# Simulate factor structures with misspecification errors

Simulate factor and bifactor structures with crossloadings, correlated
factors, and more.

## Usage

``` r
simfactor(nfactors = 3, nitems = 4, loadings = "medium",
crossloadings = 0, correlations_g = 0.3, correlations = 0,
estimator = "uls", fit = "rmsr", misfit = "close",
error_method = "cudeck", efa = FALSE,
ngenerals = 0, loadings_g = "medium",
pure = FALSE,
lambda = NULL, Phi = NULL, Psi = NULL)
```

## Arguments

- nfactors:

  Number of factors.

- nitems:

  Number of items per factor.

- loadings:

  Loadings' magnitude on the factors: "low", "medium" or "high".
  Defaults to "medium".

- crossloadings:

  Magnitude of the cross-loadings among the group factors. Defaults to
  0.

- correlations_g:

  Correlation among the general factors. Defaults to 0.3.

- correlations:

  Correlation among the factors. Defaults to 0.

- estimator:

  Estimator used to generate population error. Defaults to "uls".

- fit:

  Fit index used to control the population error. One of `"rmsr"`,
  `"rmsea"`, `"cfi"`, or `"raw"` for the estimator discrepancy.

- misfit:

  Target value of the selected fit index. For RMSR, `"close"` and
  `"acceptable"` use 5 and 10 percent of the mean communality. A numeric
  zero or `"zero"` requests the model without population error.

- error_method:

  Method used to control population error: c("yuan", "cudeck"). Defaults
  to "cudeck".

- efa:

  Reproduce the error with EFA or CFA. Defaults to FALSE (CFA).

- ngenerals:

  Number of general factors.

- loadings_g:

  Loadings' magnitude on the general factors: "low", "medium" or "high".
  Defaults to "medium".

- pure:

  Fix a pure item on each general factor. Defaults to FALSE.

- lambda:

  Custom loading matrix. If Phi is NULL, then all the factors will be
  correlated at the value given in correlations.

- Phi:

  Custom Phi matrix. If lambda is NULL, then Phi should be conformable
  to the loading matrix specified with the above arguments.

- Psi:

  Custom residual covariance matrix. Its off-diagonal entries specify
  residual covariances. Its diagonal is set to the uniquenesses.

## Value

List with the following objects:

- lambda:

  Population loading matrix.

- Phi:

  Population factor correlation matrix.

- Psi:

  Population covariance matrix between the errors.

- R:

  Model correlation matrix.

- R_error:

  Model correlation matrix with misspecification errors.

- uniquenesses:

  Population uniquenesses.

- delta:

  Population discrepancy corresponding to the requested misfit.

- fit, misfit:

  The fit index and the misfit target used.

## Details

The population correlation matrix is
\$\$R=\Lambda\Phi\Lambda^\top+\Psi,\$\$ where \\\Phi\\ is the factor
correlation matrix and \\\Psi\\ is the residual covariance. Each
uniqueness is one minus the corresponding diagonal of the common
covariance \\\Lambda\Phi\Lambda^\top\\. This makes each response have
unit variance. `R_error` is the population matrix after the requested
misspecification is added. With `misfit = 0` it equals `R`. Sampling
from either matrix adds a separate source of variation.

`simfactor` generates bi-factor and generalized bifactor patterns with
cross-loadings, pure items and correlations among the general and group
factors. When `crossloadings` is different than 0, one cross-loading is
introduced for an item pertaining to each group factor. When `pure` is
TRUE, one item loading of each group factor is removed so that the item
loads entirely on the general factor. To maintain the item communalities
constant upon these modifications, the item loading on the other factors
may shrink (if adding cross-loadings) or increase (if setting pure
items).

Loading magnitudes may range between 0.3-0.5 ("low"), 0.4-0.6 ("medium")
and 0.5-0.7 ("high"). Custom ranges can be supplied as vectors (i.e.,
c(0.2, 0.5))

## References

Cudeck, R., & Browne, M. W. (1992). Constructing a covariance matrix
that yields a specified minimizer and a specified minimum discrepancy
function value. *Psychometrika, 57*(3), 357–369.
[doi:10.1007/BF02295424](https://doi.org/10.1007/BF02295424)

Jiménez, M., Abad, F. J., Garcia-Garzon, E., & Garrido, L. E. (2023).
Exploratory Bi-factor Analysis with Multiple General Factors.
*Multivariate Behavioral Research, 58*(6), 1072–1089.
[doi:10.1080/00273171.2023.2189571](https://doi.org/10.1080/00273171.2023.2189571)

Jiménez, M., Abad, F. J., Garcia-Garzon, E., Golino, H., Christensen, A.
P., & Garrido, L. E. (2023). Dimensionality assessment in bifactor
structures with multiple general factors: A network psychometrics
approach. *Psychological Methods*. Advance online publication.
[doi:10.1037/met0000590](https://doi.org/10.1037/met0000590)

Yuan, K.-H., & Hayashi, K. (2003). Bootstrap approach to inference and
power analysis based on three test statistics for covariance structure
models. *British Journal of Mathematical and Statistical Psychology,
56*(1), 93–110.
[doi:10.1348/000711003321645368](https://doi.org/10.1348/000711003321645368)

## Examples

``` r
set.seed(12)
sim <- simfactor(nfactors = 2, nitems = 3, correlations = 0.4,
                 misfit = 0)
common <- sim$lambda %*% sim$Phi %*% t(sim$lambda)
max(abs(sim$R - (common + sim$Psi)))
#> [1] 0
# Sample 200 continuous responses from the population model
responses <- matrix(rnorm(200 * 6), 200, 6) %*% chol(sim$R)
round(cor(responses)[1:3, 1:3], 2)
#>       item1 item2 item3
#> item1  1.00  0.26  0.33
#> item2  0.26  1.00  0.39
#> item3  0.33  0.39  1.00
```
