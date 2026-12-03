# Confirmatory Factor Analysis and Structural Equation Modeling

Fit confirmatory factor analysis and latent-variable structural equation
models using lavaan model syntax and the optimization infrastructure of
latent.

## Usage

``` r
lcfa(data = NULL, model = NULL, estimator = "ml",
     ordered = FALSE, group = NULL,
     sample.cov = NULL, sample.mean = NULL, sample.nobs = NULL,
     positive = FALSE, penalties = FALSE,
     missing = "pairwise.complete.obs",
     std.lv = FALSE, std.ov = FALSE,
     meanstructure = TRUE,
     parameterization = NULL,
     likelihood = NULL, se = TRUE,
     control = NULL, message = FALSE,
     do.fit = TRUE, control.moments = NULL, ..., start = NULL)
```

## Arguments

- data:

  Optional data frame or matrix containing the observed variables. If
  NULL, sample.cov and sample.nobs must be supplied.

- model:

  Confirmatory factor or latent structural equation model specified
  using lavaan syntax.

- estimator:

  Estimation method. Available options include `"ml"`, `"uls"`, and
  `"dwls"`. The value `"fiml"` requests direct pattern-likelihood FIML
  unless `missing = "fiml"` is supplied explicitly.

- ordered:

  Logical value indicating whether indicators are ordinal. The character
  value `"yule"` requests Yule correlations.

- group:

  Optional character string identifying the grouping variable.

- sample.cov:

  Optional sample covariance matrix or list of covariance matrices. Used
  when data is NULL.

- sample.mean:

  Optional sample mean vector or list of vectors. Required when data is
  NULL and meanstructure = TRUE.

- sample.nobs:

  Optional number of observations, or one value per group, used when
  data is NULL.

- positive:

  Logical. If `TRUE`, estimate the residual and latent covariance
  matrices using sparse Cholesky factors. Each free variance or
  covariance contributes one Euclidean coordinate. Zeros specified in
  the model apply to the covariance matrix itself.

- penalties:

  Logical value or list controlling regularization. With
  `positive = TRUE`, `penalties = TRUE` applies the `logdetR` penalty to
  the latent and residual correlation matrices.

- missing:

  Missing-data method. `"ml"` uses direct pattern-likelihood FIML.
  `"fiml"` first estimates saturated incomplete-data moments with
  [`lmvnorm()`](https://marcosjnez.github.io/latent/reference/lmvnorm.md)
  and then fits CFA as a deterministic multistep estimator.

- std.lv:

  Logical. Standardize latent variables.

- std.ov:

  Logical. Standardize observed variables. With direct or
  saturated-moment FIML, raw variables are standardized within
  substantive groups before missingness patterns are constructed;
  observed-variable means remain freely estimated.

- meanstructure:

  Logical. Estimate the observed-variable mean structure.

- parameterization:

  Optional parameterization specification.

- likelihood:

  Character string controlling the normal/Wishart likelihood convention.

- se:

  Logical or character. `TRUE`, `"standard"`, and `"information"` use
  standard sampling covariance matrices for the sample statistics.
  `"robust"` requests robust sampling covariance matrices where
  implemented. `FALSE` skips computation of the final CFA standard
  errors. Ordinary ML and direct FIML use information from the
  likelihood; multistep analyses propagate the covariance of their
  parent statistics with
  [`se.multistep()`](https://marcosjnez.github.io/latent/reference/se.multistep.md).

- control:

  Optional list of CFA optimization controls. These are separate from
  `control.moments`. The default optimizer is L-BFGS.

- message:

  Logical. Print progress messages.

- do.fit:

  Logical. If `FALSE`, return the prepared but unfitted `"lcfa"` or
  `"multistep_lcfa"` object.

- control.moments:

  Optional named list passed as `control` to the sample-moment
  estimators
  ([`lpoly()`](https://marcosjnez.github.io/latent/reference/lpoly.md),
  [`lpearson()`](https://marcosjnez.github.io/latent/reference/lpearson.md),
  [`lmean()`](https://marcosjnez.github.io/latent/reference/lmean.md),
  [`lyule()`](https://marcosjnez.github.io/latent/reference/lyule.md),
  or
  [`lmvnorm()`](https://marcosjnez.github.io/latent/reference/lmvnorm.md)).
  For example, `list(cores = 4L)` requests four OpenMP threads for
  [`polyfast()`](https://marcosjnez.github.io/latent/reference/latent-internal.md)
  polychoric estimation. The two-step ACOV does not use `cores` or
  explicit OpenMP. NULL uses the moment estimators' own defaults,
  independently of `control`. Group suffixes and uncertainty propagation
  are set internally. This argument has no effect when no separate
  moment estimator is fitted (for example, supplied sample moments or
  direct FIML).

- ...:

  Additional arguments passed to lavaan and the sample-statistic
  estimators where applicable.

- start:

  Optional named list of starting values, for example
  `start = list(lambda = L)` for a loading matrix `L`. Supply a complete
  block or use names or dimnames to set individual entries. Unspecified
  entries and entries set to `NA` keep their generated starting values.
  The supplied values apply to each random start.

## Value

An S4 object of class `"lcfa"` for ordinary likelihood analyses, or
`"multistep_lcfa"` when at least one parent object is marked for
uncertainty propagation.

## Details

With `positive = TRUE`, the optimizer stores the free lower-triangular
Cholesky entries in column order. Free diagonal entries are log pivots.
Rows with a fixed variance are scaled to that variance and have no free
pivot. Fixed off-diagonal entries in a partially free matrix must be
zero. A covariance label can be shared when it has the same Cholesky
mapping, as with equal variances in a diagonal residual matrix or
identical covariance matrices across groups.

The `xpsi` and `xtheta` entries of `start` accept compact coordinate
vectors or square factors \\X\\ representing `crossprod(X)`. For
multiple groups, append the group label to the block name, for example
`xtheta.Pasteur`.

Positive polychoric and Yule models fit correlations, as does DWLS with
standardized Pearson correlations. The loadings and residual covariances
are on the response scale. Fitted correlations standardize the implied
covariance on that scale. For Yule and standardized Pearson
correlations, a residual variance without an explicit fixed value is set
to one to identify the response scale. Standardized Pearson DWLS retains
the diagonal of the supplied or estimated sample statistic, including
the finite-sample scaling for the normal likelihood.

Fitted objects retain the estimated factor order and signs. Sorting is
available only through `latInspect(fit, sort = TRUE)` and does not
modify the fitted object or its standard-error calculations.

The model-implied observed means are computed as
\$\$\widehat{\mu}\_y=\nu+\Lambda\mu\_\eta,\$\$ where \\\nu\\ contains
observed-variable intercepts and \\\mu\_\eta\\ contains latent-factor
means. With latent structural regressions,
\$\$\eta=\alpha+B\eta+\zeta,\$\$ define \\A=(I-B)^{-1}\\. The total
latent moments are then \$\$\mu\_\eta=A\alpha\$\$ and
\$\$\Sigma\_\eta=A\Psi A^T.\$\$ Thus, \\\alpha\\ contains structural
intercepts and \\\Psi\\ contains latent disturbance covariances whenever
\\B\\ is nonzero. In CFA, \\B=0\\, so \\A=I\\, \\\mu\_\eta=\alpha\\, and
\\\Sigma\_\eta=\Psi\\. For ordinal models, standardized model thresholds
are computed from the unstandardized thresholds, model-implied means,
and model-implied variances.

Direct FIML creates one likelihood contribution for every missingness
pattern and substantive group. Saturated-moment FIML instead stores one
`lmvnorm` source object in `extra`; its uncertainty is propagated
automatically.

## Examples

``` r
if (FALSE) { # \dontrun{
HS.model <- '
  visual  =~ x1 + x2 + x3
  textual =~ x4 + x5 + x6
  speed   =~ x7 + x8 + x9
'
fit <- lcfa(model = HS.model, data = HolzingerSwineford1939)
} # }
```
