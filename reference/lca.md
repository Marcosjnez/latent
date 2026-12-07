# Latent Class and Hidden Markov Models

`lca()` estimates latent class models in which the measurement model may
contain Gaussian indicators, multinomial indicators, or both. Class
membership probabilities can be unconditional or modeled as a softmax
transformation of observed covariates. Distal outcomes can also be
included and modeled conditionally on the latent classes. The function
supports one-step estimation, Bakk–Kuha two-step estimation, ML
three-step estimation with modal or proportional classification, and
class enumeration by passing several values to `nclasses`.

## Usage

``` r
lca(data, nclasses = 1L, gaussian = NULL, multinomial = NULL,
    covariates = NULL, outcomes = NULL, model = NULL, weights = NULL,
    adjustment = "bk", classification = "modal", penalties = TRUE,
    start = NULL, control = NULL, do.fit = TRUE, verbose = TRUE,
    time = NULL, id = NULL, se = FALSE, transition = NULL)
```

## Arguments

- data:

  A `data.frame` containing the observed variables. Variables listed in
  `gaussian` and/or `multinomial` are used as indicators. Variables
  listed in `covariates` are used to predict class membership. Variables
  listed in `outcomes` are treated as distal outcomes.

- nclasses:

  A positive integer giving the number of latent classes. If a vector of
  positive integers is supplied, one model is fitted for each value and
  the result is returned as a list of fitted models (class enumeration).

- gaussian:

  Optional character vector with the names of variables in `data` to be
  modeled as Gaussian indicators. These variables are modeled with
  class-specific means and variances. If residual covariance terms
  involving Gaussian indicators are specified in `model`, the
  corresponding variables are modeled jointly with a class-specific
  multivariate Gaussian distribution.

- multinomial:

  Optional character vector with the names of variables in `data` to be
  modeled as multinomial indicators. These variables are converted to
  factors internally. The first factor level is used as the reference
  category for the softmax transformation. Variables with more than 30
  observed categories are not allowed because estimated probabilities
  would be unreliable.

- covariates:

  Optional character vector with the names of variables in `data` used
  to predict latent class membership. Internally, an intercept is always
  included. Character covariates are converted to factors and factors
  are dummy-coded using
  [`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html).
  Observations with missing values in the covariates are removed before
  estimation for ordinary latent class models. In temporal models, only
  the covariates at the first observation of each trajectory are used.
  These values must be observed.

- outcomes:

  Optional distal outcomes. It can be either a character vector with
  variable names in `data`, or a named list specifying the likelihood
  for each outcome. If a character vector is supplied, numeric variables
  are treated as Gaussian outcomes and non-numeric variables as
  multinomial outcomes. If a list is supplied, supported names are
  `gaussian` and `multinomial`. For example,
  `outcomes = c("y1", "y2", "z")` automatically assigns numeric outcomes
  to the Gaussian likelihood and non-numeric outcomes to the multinomial
  likelihood; `outcomes = list(gaussian = c("y1", "y2"))` adds Gaussian
  distal outcomes; and `outcomes = list(multinomial = "z")` adds a
  multinomial distal outcome. It is possible to predict different types
  of outcomes at a time using
  `outcomes = list(gaussian = c("y1", "y2"), multinomial = "z")`

- model:

  Optional model specification. This can be a named list used to fix
  parameters, impose equality constraints, or provide custom parameter
  labels. Names should match internal parameter blocks, for example
  `beta`, Gaussian or multinomial item names, or `Sigma|Class<i>` for
  multivariate Gaussian blocks. Character strings containing
  residual-dependency syntax such as `"y1 ~~ y2"` or `"u1 ~~ u2 ~~ u3"`
  are also used to identify residual covariances or residual
  associations. If an object of class `"llca"` is supplied, its model
  parameters are reused while the class-membership regression
  coefficients are re-estimated. If the supplied object also inherits
  from `"multistage"`, previous `"llca"` objects stored in its `extra`
  slot are traversed recursively so that parameters fixed in earlier
  stages are retained.

- weights:

  Optional numeric vector of observation weights, with one value per row
  of `data`. In temporal models, supply one positive weight per
  trajectory, in order of first appearance of the IDs in the input data.

- adjustment:

  Character string selecting the estimation strategy when `covariates`
  are supplied. Use `"none"` for one-step estimation, `"bk"` for the
  Bakk–Kuha two-step method, or `"ml"` for the ML three-step correction
  based on classification error. Defaults to `"bk"` for ordinary latent
  class models. Temporal models use one-step estimation (`"none"`).

- classification:

  Character string used when `adjustment = "ml"`. Use `"modal"` for
  modal assignment or `"prop"` for proportional assignment when
  estimating the classification-error matrix.

- penalties:

  Logical value or named list controlling regularization. If `FALSE`, no
  penalties are used. If `TRUE`, default penalties are used. If a named
  list is supplied, missing penalty blocks are filled with their
  defaults. Valid penalty blocks are `beta`, `class`, `prob`, `var`, and
  `Sigma`. The default is
  `list(beta = list(alpha = 0), class = list(alpha = 1), prob = list(alpha = 1), var = list(alpha = 1), Sigma = list(alpha = 1))`.
  The `beta` block may also contain `lambda` and `power` for ridge-type
  regularization.

- start:

  Optional named list of starting values. Names should correspond to
  parameter blocks in the model. Supplied values replace the
  corresponding default initial values, allowing partial specification
  of starting values. Use `start$transition` for a positive transition
  matrix whose columns sum to one, or `start$logtransition` for its
  reference logits. With a transition regression containing an
  intercept, these initialize the intercepts. Use
  `start$transition_beta` to specify slopes as well.

- control:

  Optional list of optimization and estimation controls. Common entries
  include `rstarts` for the number of random starts, `cores` for
  parallel computation, `maxit` for the maximum number of optimizer
  iterations, and `opt` for the optimization algorithm. Available
  optimization methods include `"grad"`, `"lbfgs"`, `"newton"`, and
  `"em"`. Convergence controls include `eps`, `df_eps`, and `step_eps`.
  When `opt = "em"`, `maxit` controls the maximum number of outer EM
  iterations. The numerical optimizer used in the M step is selected
  with `mopt`; available options are `"grad"`, `"lbfgs"`, and
  `"newton"`. `mstep_maxit` controls the maximum number of iterations
  within each M step and `mstep_eps` its convergence tolerance. Missing
  entries are replaced by internal defaults.

- do.fit:

  Logical. If `TRUE`, the model is estimated. If `FALSE`, the function
  returns an object containing the processed data, model structure, and
  optimization setup, but without running the optimizer.

- verbose:

  Logical. If `TRUE`, progress information is printed, especially when
  fitting several values of `nclasses`.

- time:

  Optional name of the time variable. Observations are sorted by time
  within each trajectory. Times must be unique within a trajectory. If
  omitted, or if every trajectory has a single observation, an ordinary
  latent class model is estimated.

- id:

  Optional name of the trajectory variable. When `time` is supplied and
  `id = NULL`, all observations form one trajectory.

- se:

  Logical. If `TRUE`, store the parameter covariance matrix and standard
  errors in `@uncertainty`. Both adjustments propagate uncertainty from
  the measurement model. The ML adjustment also accounts for estimating
  the classification-error matrix on the same observations.

- transition:

  Optional one-sided formula for HMM transition probabilities, for
  example `~ age11`. Each origin state has a multinomial logistic
  regression for the destination state, with Class1 as the reference.
  Predictors for the move from one visit to the next are taken from the
  departing visit, as in depmixS4. `NULL` and `~ 1` use a common
  transition matrix.

## Value

If `length(nclasses) == 1` and `adjustment = "none"`, an S4 object of
class `"llca"` with the following slots for both latent class and hidden
Markov models:

- `version`:

  Version of the latent package used to fit the model.

- `call`:

  The matched function call.

- `timing`:

  Elapsed optimization time. Empty when `do.fit = FALSE`.

- `dataList`:

  Processed data objects, including measurement data, covariate design
  matrix, unique response patterns, pattern weights, and mappings
  between original rows and unique patterns.

- `modelInfo`:

  Internal model structure used by the optimizer, including parameter
  labels, transformed-parameter labels, degrees of freedom, manifolds,
  transformations, estimators, and optimizer controls.

- `Optim`:

  Raw output from the optimizer. Empty when `do.fit = FALSE`.

- `parameters`:

  Estimated model parameters on the estimation scale, organized by
  parameter block. Empty when `do.fit = FALSE`.

- `transformed_pars`:

  Estimated parameters after applying model transformations, including
  class probabilities, item probabilities, variances, standard
  deviations, joint probabilities, and log-likelihood components. Empty
  when `do.fit = FALSE`.

- `uncertainty`:

  Parameter covariance, standard errors and the matrices used for
  inference, when requested.

- `extra`:

  Additional information reserved for downstream methods.

If `adjustment = "bk"` or `adjustment = "ml"`, the function returns an
S4 object of class `"multistage_llca"`, which inherits from both
`"multistage"` and `"llca"`. The final-stage model is stored in the
ordinary slots and the fitted model from the preceding stage is stored
in the `extra` slot. This allows uncertainty from earlier estimation
stages to be propagated recursively by the multistage covariance
methods.

If `nclasses` contains several values, a list of fitted objects is
returned with class `"llcalist"`.

## Details

Estimate latent class models with continuous and categorical indicators,
with optional covariates and distal outcomes. For repeated observations,
estimate a hidden Markov model with constant or covariate-dependent
transition probabilities.

The measurement model is defined by the variables supplied through
`gaussian` and `multinomial`. Variables not listed there are ignored by
the measurement model unless they are used as covariates or distal
outcomes.

For Gaussian indicators, the model estimates class-specific means and
variances. Variances are parameterized through log-variances and
transformed to the positive scale during optimization.

For multinomial indicators, the model estimates class-specific category
probabilities through a softmax parameterization. Each item is stored in
one matrix: the first rows contain probabilities and the following rows
contain their log parameters. The first log parameter is fixed to zero
for identification.

When `covariates` are supplied and `adjustment = "none"`, class
probabilities are modeled in one step through multinomial-log
coefficients stored in the `beta` parameter block. The original Class1
is the reference class, so its coefficients are fixed to zero. The
fitted object retains its native class order. Use
`latInspect(fit, sort = TRUE)` for sorted output without changing the
reference class or the fitted object.

When `adjustment = "bk"`, the measurement model is first estimated
without covariates. The structural model is then estimated with the
measurement parameters fixed. When `adjustment = "ml"`, the measurement
model is first estimated, cases are assigned to classes using either
modal or proportional classification, and the structural model is
estimated using a classification-error correction. With proportional
assignment, the standard errors account for the fitted posteriors in
both the correction and each person's structural likelihood weights.
With modal assignment, derivatives hold the winning class of each
observed response pattern fixed. This gives the local derivative for
discrete indicators with unique winners and an approximation for
continuous or mixed indicators, or ties. Both inference types use the
same person-level sandwich for this adjustment. Penalized fits use the
penalized curvature and hold the penalty calibration values fixed when
computing standard errors. A fitted model supplied through `model`
provides measurement parameters. Propagating their uncertainty requires
matching participants and frequency weights across measurement fits.
Fixed classification logits require positive probabilities in every cell
of the correction matrix.

For ordinary latent class models, the function compresses the data into
unique response/covariate patterns and uses their frequencies as pattern
weights. If observation weights are supplied through `weights`, they are
incorporated into the pattern weights.

Temporal models retain all observations. Each adjacent pair of
observations within a trajectory represents one transition, irrespective
of the elapsed time. In `transition`, columns correspond to the previous
state and rows to the next state. Use `model$logtransition` to constrain
the transition logits for a common matrix. With transition predictors,
`model$transition_beta` and `start$transition_beta` specify coefficients
indexed by destination state, origin state and design-matrix column.
Standard R formula coding is used for factors and interactions. The
first destination's coefficients are zero by default. Outcomes
contribute at their observed times, conditional on the current state.

Residual dependencies can be requested with covariance-style syntax in
`model`. For Gaussian indicators, terms such as `"y1 ~~ y2"` define
class-specific residual covariance parameters. For multinomial
indicators, dependency syntax defines joint categorical response blocks.
For example, `"u1 ~~ u2"` replaces the locally independent likelihood
contribution of `u1` and `u2` by a joint multinomial contribution for
`u1.u2`. Similarly, a connected dependency such as `"u1 ~~ u2 ~~ u3"`
defines one joint variable `u1.u2.u3`. Pairwise interaction parameters
are used to build the joint log-probabilities, and the marginal item
probabilities are recovered from the joint probabilities by summing over
the relevant joint levels. A partially observed block contributes the
sum of the joint probabilities consistent with its observed responses.

When `control$opt = "em"`, posterior class-membership probabilities are
updated in the E step. For temporal models, the forward-backward
recursion also gives posterior probabilities for transitions between
adjacent states. These probabilities are held fixed while the expected
complete-data objective is numerically minimized in the M step. The M
step can use gradient descent, L-BFGS, or the Newton trust-region
optimizer. After convergence, model fit and post-estimation derivatives
are evaluated using the observed-data likelihood.

## References

None yet.

## Examples

``` r
if (FALSE) { # \dontrun{
# Three-class model for categorical indicators
fit <- lca(
  data = gss82,
  nclasses = 3L,
  multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
  penalties = TRUE
)

fit
summary(fit)
getfit(fit)

latInspect(fit, what = "coefs", digits = 3)
latInspect(fit, what = "profile", digits = 3)
latInspect(fit, what = "posterior", digits = 3)

# Class enumeration
fits <- lca(
  data = gss82,
  nclasses = 1:4,
  multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
  penalties = TRUE
)

# Latent class regression with Bakk--Kuha adjustment
fit_bk <- lca(
  data = empathy,
  nclasses = 4L,
  gaussian = c("ec1", "ec2", "ec3", "ec4", "ec5", "ec6"),
  covariates = c("sex", "pt1", "pt2", "pt3", "pt4"),
  outcomes = list(gaussian = c("pt5", "pt6")),
  adjustment = "bk"
)

# Hidden Markov model for repeated measurements within subjects
fit_hmm <- lca(
  data = datasets::Indometh,
  nclasses = 2L,
  gaussian = "conc",
  time = "time", id = "Subject",
  control = list(opt = "em")
)
smoothed <- latInspect(fit_hmm, "smoothed", sort = FALSE)
smoothed[["1"]] # Subject 1, with one row per observation time
moves <- latInspect(fit_hmm, "posterior_transition", sort = FALSE)
moves[["1"]][["0.5"]] # Subject 1, from 0.25 to 0.5 hours
latInspect(fit_hmm, "posterior_transition", polish = TRUE)

# Evaluate the transition matrix for a move starting at 2 hours
fit_time <- lca(datasets::Indometh, nclasses = 2L, gaussian = "conc",
                time = "time", id = "Subject", transition = ~ time,
                control = list(opt = "em"))
latInspect(fit_time, "transition", newdata = data.frame(time = 2), sort = FALSE)
} # }
```
