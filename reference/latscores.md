# Factor Scores and Their Prediction Errors

Compute continuous factor scores from a fitted lcfa or lefa model, using
closed-form weights. No numerical optimization or score Hessian is
needed.

## Usage

``` r
latscores(
  fit,
  data = NULL,
  method = "regression",
  se = TRUE,
  missing = "patterns",
  center = NULL,
  scale = NULL,
  do.fit = TRUE,
  message = FALSE,
  control = NULL
)

# S3 method for class 'latscores'
se(x, type = "prediction", digits = NULL, ..., fit = x)

# S3 method for class 'latscores'
vcov(object, person = NULL, group = NULL, ...)

# S3 method for class 'latscores'
latInspect(x, what = "est", sort = TRUE, ..., fit = x, digits = 4L)
```

## Arguments

- fit:

  A fitted lcfa or lefa object.

- data:

  Raw observations; NULL uses the original fitting data. A matrix or
  data frame is accepted. For multiple groups, use the fitting group
  column, or a named list of matrices/data frames (one per fitted
  group). Columns are matched by name. For a conditional model, include
  the fitted exogenous predictors. In an unnamed matrix, supply the
  indicators in model order followed by the predictors in the column
  order of Gamma.

- method:

  One of "regression", "tenBerge", "Bartlett", "Harman", or "Green",
  ignoring case. "determinant", "Krijnen", and "McDonald" are aliases
  for tenBerge; "OLS" is an alias for Harman.

- se:

  Logical. Store model-based prediction errors. These treat fitted
  measurement-model parameters as fixed; they do not include uncertainty
  from estimating loadings, covariances, means, or standardization
  constants.

- missing:

  "patterns" uses each person's observed indicators; "complete" returns
  NA scores for incomplete rows without deleting them. Regression
  permits any pattern, including no observed indicators (the fitted
  latent mean at that person's predictor values). Missing exogenous
  predictors give missing scores and prediction errors for that row.
  Other methods require full column rank within every scored pattern and
  stop if that requirement is not met.

- center, scale:

  Optional raw-data centering and scaling constants, as vectors in
  indicator order (or named vectors), or lists by fitted group. Scalars
  are recycled. Defaults reproduce the fitted model's scale and fitted
  observed means, using training data, never the new scoring sample.
  Explicit values override these defaults: scores are computed from
  sweep(sweep(data, 2, center, "-"), 2, scale, "/"). For a
  covariance-only fit without recorded means, supply center (0 for
  already centered data).

- do.fit:

  Logical. FALSE prepares the dataList and modelInfo only.

- message:

  Logical. Print a short progress message.

- control:

  Optional list; tol (default 1e-10) controls relative matrix
  rank/positive-definiteness checks. No optimizer settings are needed.

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Only "prediction" is supported for score uncertainty.

- digits:

  Optional rounding of the displayed SE matrices, not the stored SE
  vector or covariance blocks. NULL returns full precision.

- ...:

  Reserved; unsupported arguments produce an error.

- object:

  A latscores object.

- person:

  Optional row number within group; return its q by q prediction-error
  covariance. Without person, return the compact nested list of
  covariance blocks; case-to-pattern indices are in Optim\$case_pattern.

- group:

  Fitted group label or index; required for person in multigroup fits.

- what:

  One of "est", "scores", "se", "table_se", "table", "parameter_table",
  "vcov", "weights", "case.pattern", "structures", "param", "trans", or
  "model".

- sort:

  Apply the input model's display ordering and signs.

## Value

An S4 latscores object inheriting from latent, with dataList, modelInfo,
Optim, parameters, transformed_pars, uncertainty, and extra slots.
parameters\$scores is the score matrix for a single group;
multiple-group blocks are named scores.\<group\>. Optim\$weights
contains weight matrices by group and observed-data pattern, in model
units. uncertainty\$se is the labeled prediction-error SE vector.
uncertainty\$vcov holds small prediction-error covariance matrices by
group and observed-data pattern. Optim\$case_pattern identifies the
block belonging to each person. `latInspect(fs, "table_se")` returns
score-shaped SE matrices. extra\$model retains fit. With se = FALSE,
se() can compute SEs later.

## Details

Let \\\Lambda\\ be the loadings, \\\Phi\\ the total latent covariance
and \\\Theta\\ the residual covariance, so that
\\\Sigma=\Lambda\Phi\Lambda^\top+\Theta\\. Given indicator and factor
means \\\mu_y\\ and \\\mu\_\eta\\, a matrix of scoring weights \\W\\
yields the prediction \$\$\widehat{\eta}=\mu\_\eta+W^\top(y-\mu_y).\$\$
With missing indicators, the loadings, indicator covariance and residual
covariance are restricted to the indicators observed for that person.
With exogenous predictors, the latent mean adds
\\(I-B\_{struct})^{-1}\Gamma x\\. The observed mean adds this same
offset multiplied by the loading matrix. With `meanstructure = FALSE`,
ML centers predictors on their fitted group means. Conditional ULS and
DWLS use the first-stage regression intercepts at zero predictor values.
Predictors retain their original units when responses are standardized.

Regression uses \\W=\Sigma^{-1}\Lambda\Phi\\ and minimizes mean squared
linear prediction error. Bartlett uses
\\W=\Sigma^{-1}\Lambda(\Lambda^\top\Sigma^{-1}\Lambda)^{-1}\\. Harman
uses \\W=\Lambda(\Lambda^\top\Lambda)^{-1}\\. In the latter two cases
\\W^\top\Lambda=I\\, yielding conditionally unbiased scores. Green and
ten Berge preserve the model factor covariance, \\W^\top\Sigma W=\Phi\\.
Green minimizes the trace of the prediction-error covariance subject to
this constraint. The two rules coincide for orthonormal factors. The
empirical covariance of a finite sample of predicted scores can differ
from \\\Phi\\. To construct these weights, write \\\Sigma=LL^\top\\ for
its lower Cholesky factorization and let \\H\\ be the symmetric square
root of \\\Phi\\. For ten Berge take the thin singular value
decomposition of \\L^{-1}\Lambda H\\. For Green replace \\H\\ in this
decomposition by \\\Phi H\\. If \\U\\ and \\V\\ are the left and right
singular vectors, both rules then give \\W=L^{-\top}UV^\top H\\.

For every method, put \\D=W^\top\Lambda-I\\. The model-based
prediction-error covariance and standard errors are \$\$E=D\Phi
D^\top+W^\top\Theta W,\qquad \mathrm{SE}\_j=\sqrt{E\_{jj}}.\$\$ They
describe error in predicting a person's factor scores with model
parameters held fixed. Under Gaussian regression scoring, \\E\\ also
equals the posterior covariance of the factors given the observed
responses.

Only one small covariance matrix is stored per group/missingness
pattern. No covariance matrix of dimension (number of people times
factors)^2 is constructed. se() and vcov() use dedicated methods rather
than the generic multistep/multistage parameter-estimation machinery.

Native factor order and signs are retained in all slots, as in
lcfa/lefa. latInspect(..., sort = TRUE) applies the source model's
display ordering and signs. se() and vcov() retain native coordinates.

The formulas require continuous responses. Ordinal/polychoric/Yule
models are rejected because scoring numeric category codes is not
equivalent to scoring the model's underlying continuous responses.

## References

Green (1969). Best linear composites with a specified structure.
[doi:10.1007/BF02289359](https://doi.org/10.1007/BF02289359)

Krijnen, Wansbeek, and ten Berge (1996). Best linear predictors for
factor scores.
[doi:10.1080/03610929608831883](https://doi.org/10.1080/03610929608831883)

ten Berge, Krijnen, Wansbeek, and Shapiro (1999). Some new results on
correlation-preserving factor scores prediction methods.
[doi:10.1016/S0024-3795(97)10007-6](https://doi.org/10.1016/S0024-3795%2897%2910007-6)

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4", se = FALSE)
people <- HolzingerSwineford1939[1:4, ]
people$x1[2] <- NA
fs <- latscores(fit, data = people, method = "regression")
latInspect(fs, "scores", sort = FALSE)
#>       visual
#> 1 -0.9815272
#> 2 -0.5146421
#> 3 -0.6049488
#> 4  0.4701472
vcov(fs, person = 1)  # Prediction-error variance using all four indicators
#>           visual
#> visual 0.2379736
vcov(fs, person = 2)  # Prediction-error variance with x1 missing
#>           visual
#> visual 0.4338424
```
