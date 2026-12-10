# Polychoric Correlation Matrix

Estimate a polychoric correlation matrix from ordinal data using
one-step or two-step estimation.

## Usage

``` r
lpoly(data, method = "two-step", model = NULL,
      positive = FALSE, penalties = FALSE,
      start = NULL, se = TRUE, do.fit = TRUE, message = FALSE,
      control = NULL, ...)
```

## Arguments

- data:

  A data frame or matrix containing ordinal variables coded numerically.

- method:

  Character string indicating the estimation method. Available options
  are `"one-step"` and `"two-step"`.

- model:

  Optional named list used with `method = "one-step"` to fix parameters
  or impose equality constraints. Names should correspond to parameter
  blocks such as `S` or the threshold blocks. Numeric values fix
  parameters, repeated character labels impose equality constraints, and
  `NA` leaves the corresponding parameter unchanged.

- positive:

  Logical. If `TRUE`, the correlation matrix is represented as \\X^\top
  X\\, with a unit-length column of \\X\\ for each item. This gives a
  positive semidefinite matrix with unit diagonal. This option is
  available for one-step estimation.

- penalties:

  Logical value or named list controlling regularization. If `TRUE`, the
  default penalty adds \\-w\log\|R\|\\ for the correlation matrix \\R\\,
  with \\w=0.001\\. A named list such as `list(logdet = list(w = 0.01))`
  changes the weight. Two-step estimation does not use penalties.

- start:

  Optional named list of starting values used with
  `method = "one-step"`. Names should correspond to parameter blocks in
  the model. Partial matrices/vectors and `NA` values are handled in the
  same way as in
  [`lca()`](https://marcosjnez.github.io/latent/reference/lca.md).

- se:

  Logical. Compute the sampling covariance and standard errors for the
  selected method. One-step estimation uses the composite-likelihood
  sandwich covariance.

- do.fit:

  Logical. If `FALSE`, return the prepared but unfitted `"latent"`
  object.

- message:

  Logical. Print progress messages during estimation.

- control:

  Optional list of optimization controls. `cores` is a positive integer
  (default 1) controlling OpenMP threads for
  [`polyfast()`](https://marcosjnez.github.io/latent/reference/latent-internal.md)
  when obtaining the initial/two-step polychoric estimates. The two-step
  ACOV itself is not OpenMP-parallelized.

- ...:

  Additional arguments reserved for future extensions.

## Value

An S4 object of class `"latent"`. The object contains the processed data
in `dataList`, the model and optimization structures in `modelInfo`,
optimizer output in `Optim`, and the estimated parameter structures in
`parameters` and `transformed_pars`.

## Details

An observed ordered item records which interval contains an unobserved
standard normal response. Item \\j\\ takes category \\a\\ when
\\\tau\_{j,a-1}\<Z_j\le\tau\_{j,a}\\. The outer thresholds are minus and
plus infinity. For two items, \\(Z_j,Z_k)\\ has a bivariate standard
normal distribution with correlation \\\rho\_{jk}\\. The probability of
a cell is its probability over the rectangle defined by the two
intervals. The polychoric correlation is on this underlying normal
scale.

With `method = "two-step"`, each threshold is the standard normal
quantile of the observed marginal cumulative proportion. The thresholds
are held fixed while each pair's cell counts are fitted by maximum
likelihood. Items use their available responses for the thresholds and
jointly observed responses for the pair tables. The calculation of
sampling uncertainty includes estimation of the thresholds.

With `method = "one-step"`, thresholds and correlations are varied
together. The criterion sums \\-n\_{ab}\log(p\_{ab})\\ over cells and
item pairs and divides by the number of input rows, where \\n\_{ab}\\ is
the observed cell count and \\p\_{ab}\\ the fitted rectangle
probability. Each person's score sums their observed-pair contributions.
Its variation across people supplies the middle matrix of the sandwich
covariance.

The two-step method always uses the unconstrained pairwise estimator and
therefore does not support `model`, `start`, `positive`, or `penalties`.
Model constraints and custom starts are available for
`method = "one-step"`.

## See also

[`lyule`](https://marcosjnez.github.io/latent/reference/lyule.md),
[`lcfa`](https://marcosjnez.github.io/latent/reference/lcfa.md)

## Examples

``` r
items <- values[c("A", "B", "C")]
fit <- lpoly(items)
fit@transformed_pars$S
#>           A         B         C
#> A 1.0000000 0.4208005 0.2859113
#> B 0.4208005 1.0000000 0.4096406
#> C 0.2859113 0.4096406 1.0000000
fit@uncertainty$se
#> tausA[1,1] tausB[1,1] tausC[1,1]     S[2,1]     S[3,1]     S[3,2] 
#> 0.09633080 0.08527723 0.08529602 0.10661599 0.11412733 0.09393728 

joint <- lpoly(items, method = "one-step", se = FALSE)
joint@transformed_pars$S
#>           A         B         C
#> A 1.0000000 0.4208005 0.2859113
#> B 0.4208005 1.0000000 0.4096406
#> C 0.2859113 0.4096406 1.0000000
```
