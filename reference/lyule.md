# Yule Correlation Matrix

Estimate a matrix of pairwise Yule association coefficients and their
asymptotic standard errors from categorical data.

## Usage

``` r
lyule(data, model = NULL, do.fit = TRUE, control = NULL, ..., se = TRUE)
```

## Arguments

- data:

  A data frame or matrix containing categorical observed variables.
  Factor, integer, logical, and numeric variables are supported by the
  underlying Yule association routine.

- model:

  Optional model specification reserved for internal model setup.

- do.fit:

  Logical. If `FALSE`, return the prepared but unfitted `"latent"`
  object.

- control:

  Optional list. `ipfp_maxit` (default 2000) and `ipfp_tol` (default
  `1e-12`) control the iterations that balance the contingency table.
  `pinv_tol` (default `1e-12`) controls the pseudoinverse used to
  calculate sampling uncertainty.

- ...:

  Additional arguments reserved for future extensions.

- se:

  Logical. Compute the sampling covariance and standard errors.

## Value

An S4 object of class `"latent"`. The object contains the processed data
in `dataList`, the parameter and optimization structures in `modelInfo`,
the direct estimates in `Optim`, their sampling covariance in
`uncertainty`, and the estimated parameter structures in `parameters`
and `transformed_pars`.

## Details

For each pair, the jointly observed responses form an ordered
contingency table. The routine orders numeric categories by value and
factors by their level order. It drops empty margins for that pair.
Iterative row and column scaling seeks a table of probabilities \\P\\
with uniform margins while preserving the original table's association
structure. Zero cells stay zero during scaling.

For \\r\\ rows and \\s\\ columns, let \\u\\ and \\v\\ be the scores
\\1,\ldots,r\\ and \\1,\ldots,s\\, respectively, each centered and
scaled to variance one under its uniform margin. The coefficient is
\\u^\top P v\\ when the uniform margins are attained. It measures
agreement in category order. For a positive two-by-two table with odds
ratio \\\omega\\, it is Yule's coefficient of colligation,
\\(\sqrt{\omega}-1)/(\sqrt{\omega}+1)\\.

The diagonal of the association matrix is fixed to one. Each
off-diagonal standard error uses its pair's table and available sample
size. The standalone fit stores their squared standard errors in a
diagonal `fit@uncertainty$vcov`. Cross-pair sampling covariances are
omitted.

## See also

[`lpoly`](https://marcosjnez.github.io/latent/reference/lpoly.md),
[`lpearson`](https://marcosjnez.github.io/latent/reference/lpearson.md)

## Examples

``` r
fit <- lyule(values[c("A", "B")])
fit@transformed_pars$S
#>           A         B
#> A 1.0000000 0.3046299
#> B 0.3046299 1.0000000
tab <- table(values$A, values$B)
odds <- tab[1, 1] * tab[2, 2] / (tab[1, 2] * tab[2, 1])
(sqrt(odds) - 1) / (sqrt(odds) + 1)
#> [1] 0.3046299
```
