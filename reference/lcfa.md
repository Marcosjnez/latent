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
  using lavaan syntax. With continuous ML, ULS, or DWLS, a regression
  such as `ability ~ age + education` estimates the effects of observed
  exogenous predictors on a latent factor. Both least-squares estimators
  support ordinal indicators with `ordered = TRUE` or
  `ordered = "yule"`.

- estimator:

  Estimation method. Available options include `"ml"`, `"uls"`, and
  `"dwls"`. The value `"fiml"` requests direct pattern-likelihood FIML
  by default. See `missing` for the treatment of incomplete responses.

- ordered:

  Set to `FALSE` for continuous indicators, `TRUE` for polychoric
  correlations, or `"yule"` for Yule associations.

- group:

  Optional character string identifying the grouping variable.

- sample.cov:

  Optional sample covariance matrix or list of covariance matrices. Used
  when data is NULL. Models with observed predictors need the joint
  covariance matrix of the indicators and predictors, including their
  cross-covariances.

- sample.mean:

  Optional sample mean vector or list of vectors. Required when data is
  NULL and meanstructure = TRUE. Include the predictor means in a model
  with observed predictors.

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
  and then fits CFA as a deterministic multistep estimator. For ML with
  observed exogenous predictors, both `"ml"` and `"fiml"` use direct
  conditional FIML. For ULS and DWLS with predictors,
  `"pairwise.complete.obs"` uses the available responses and
  `"complete.obs"` uses complete cases.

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
  For ULS and DWLS with predictors, sandwich standard errors propagate
  the full sampling covariance of the intercepts or thresholds, slopes,
  and residual covariances or correlations. For continuous indicators
  the default DWLS weights use normal-theory sampling variances. With
  raw data, `se = "robust"` uses empirical sampling variances for the
  weights as well as the empirical sampling covariance for the standard
  errors. Conditional Yule models use an empirical sampling covariance
  for both `"standard"` and `"robust"`. For ULS the sampling covariance
  is used only for the standard errors.

- control:

  Optional list of CFA optimization controls. These are separate from
  `control.moments`. The default optimizer is L-BFGS.

- message:

  Logical. Print progress messages.

- do.fit:

  Logical. Set to `FALSE` to return the model setup before estimation.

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
  latent moment estimator is fitted (for example, supplied sample
  moments, direct FIML, or ULS and DWLS with observed predictors).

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

An S4 object of class `"lcfa"` for ordinary likelihood analyses and
conditional ULS or DWLS, or `"multistep_lcfa"` when at least one parent
object is marked for uncertainty propagation.

## Details

In a continuous measurement model, each person's response vector
satisfies \$\$y=\nu+\Lambda\eta+\epsilon.\$\$ Rows of the loading matrix
correspond to indicators and columns to factors. With factor mean
\\\mu\_\eta\\, covariance \\\Sigma\_\eta\\ and residual covariance
\\\Theta\\, the implied response covariance is
\$\$\Sigma_y=\Lambda\Sigma\_\eta\Lambda^\top+\Theta.\$\$ Thus an
indicator pair can covary through a common factor or an explicitly
modeled residual covariance. The syntax `f =~ y1 + y2 + y3` specifies
loadings, `y1 ~~ y2` a residual covariance and `f ~ x` a regression on
an observed predictor. With the usual lavaan marker-variable
identification the first loading fixes the factor's units. With
`std.lv = TRUE`, the latent variance (disturbance variance for a
regressed factor) sets its scale instead.

For a complete continuous response, the Gaussian negative log
likelihood, apart from constants, contributes
\$\$\tfrac12\\\log\|\Sigma_y\|+(y-\mu_y)^\top\Sigma_y^{-1}(y-\mu_y)\\.\$\$
With predictors use the conditional mean and covariance described below.
Direct FIML uses each person's observed response subvector and the
matching rows and columns of the fitted moments. Least squares instead
compares observed statistics \\s\\ to the model predictions \\m\\ using
\\(s-m)^\top W(s-m)/2\\. The vector and weights follow the estimator's
representation of means, covariance entries or ordinal statistics. When
a symmetric covariance matrix is compared in full, an off-diagonal
discrepancy appears at both symmetric positions.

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
covariance on that scale. For marginal Yule and standardized Pearson
correlations, a residual variance without an explicit fixed value is set
to one to identify the response scale. Standardized Pearson DWLS retains
the diagonal of the supplied or estimated sample statistic, including
the finite-sample scaling for the normal likelihood.

Fitted objects retain the estimated factor order and signs. For a sorted
display, use
[`latInspect()`](https://marcosjnez.github.io/latent/reference/latInspect.md)
with `sort = TRUE`. Standard errors are computed in the original
coordinates.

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

With observed exogenous predictors \\x\\, the structural equation is
\$\$\eta=\alpha+B\eta+\Gamma x+\zeta.\$\$ Rows of `Gamma` correspond to
factors and columns to predictors. The conditional response intercept is
\\\nu+\Lambda A\alpha\\, the response slopes are \\\Lambda A\Gamma\\,
and the conditional response covariance is \\\Lambda A\Psi
A^T\Lambda^T+\Theta\\. `latInspect(fit, "Gamma", sort = FALSE)` returns
the direct effects in model order. `latInspect(fit, "slopes")` returns
their implied effects on the indicators. Use `start = list(Gamma = G)`
for a starting matrix. With `meanstructure = FALSE`, ML centers the
predictors and profiles out the response intercepts. Continuous ULS and
DWLS retain the unrestricted first-stage intercepts at zero predictor
values. In a multigroup model, specify a fixed-zero path such as
`eta ~ 0*age` in a group with no predictor effects. Numeric columns,
including precomputed contrasts and spline basis columns, can be
predictors. `std.ov = TRUE` standardizes the continuous responses and
retains the supplied predictor units. Rows with missing predictor values
are excluded.

Conditional ULS and DWLS compare first-stage response regressions with
the slopes and residual covariances implied by the factor model. With
ordinal indicators the fitted statistics are the probit thresholds and
slopes and the predictor-adjusted associations between items. With
`ordered = TRUE` these are residual polychoric correlations. With
`ordered = "yule"`, the marginal category probabilities follow ordinal
probit regressions. For each item pair the joint probabilities have
those margins and common odds ratios across predictor values. Balancing
the fitted table to uniform margins gives the Yule coefficient used in
the factor model. For binary items this is Yule's Y. Factor-implied
correlations therefore describe association on the Yule scale. Each pair
must have enough jointly observed responses to identify finite odds
ratios. Perfect association can preclude a finite estimate. DWLS uses
the inverse sampling variance of each statistic. The joint sampling
covariance includes uncertainty from fitting the margins. ULS gives unit
weight to each distinct statistic, counting each residual covariance or
correlation once. Under the theta parameterization, each indicator slope
is divided by the conditional standard deviation of its underlying
response. `latInspect(fit, "slopes")` reports the slopes on this probit
scale. For example, with underlying response intercept \\a_j\\, slope
vector \\d_j\\, conditional standard deviation \\\sigma_j\\ and cutpoint
\\\kappa\_{jc}\\, the cumulative probability for category \\c\\ is
\$\$\Pr(Y_j\le c\mid x)=\Phi\\(\kappa\_{jc}-a_j-d_j^\top
x)/\sigma_j\\.\$\$ Here \\\Phi\\ is the standard normal distribution
function.

Direct FIML creates one likelihood contribution for every missingness
pattern and substantive group. Saturated-moment FIML instead stores one
`lmvnorm` source object in `extra`; its uncertainty is propagated
automatically.

## Examples

``` r
set.seed(1)
HS <- HolzingerSwineford1939
model <- 'visual =~ x1 + x2 + x3 + x4
          visual ~ ageyr'
fit <- lcfa(data = HS, model = model, se = FALSE)
latInspect(fit, "Gamma", sort = FALSE)   # Age effect on the factor
#> $Gamma
#>              ageyr
#> visual -0.07114755
#> 
latInspect(fit, "slopes", sort = FALSE)  # Age effects on the indicators
#> $slopes
#>          ageyr
#> x1 -0.07114755
#> x2 -0.03844261
#> x3 -0.04931370
#> x4 -0.03892943
#> 

# Ordinal ULS using the first three indicators
items <- c("x1", "x2", "x3")
binary <- as.data.frame(lapply(HS[items], function(x) as.integer(x > median(x))))
ordinal <- lcfa(data = binary, model = "visual =~ x1 + x2 + x3",
                estimator = "uls", ordered = TRUE, se = FALSE)
latInspect(ordinal, "implied.thresholds")
#> $tauhat
#>       threshold
#> x1|t1 0.1126614
#> x2|t1 0.1800124
#> x3|t1 0.1126614
#> 
```
