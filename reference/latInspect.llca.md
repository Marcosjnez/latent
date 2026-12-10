# Inspect fitted latent class and hidden Markov models

Extract model-implied class probabilities, posterior probabilities,
class-conditional response profiles, fit statistics, response-pattern
summaries, classification-error matrices, and optimization diagnostics
from fitted `"llca"` objects.

## Usage

``` r
# S3 method for class 'llca'
latInspect(
  x,
  what = "profile",
  digits = 4L,
  sort = TRUE,
  ...,
  fit = x,
  polish = FALSE,
  newdata = NULL
)

# S3 method for class 'llcalist'
latInspect(
  x,
  what = "profile",
  digits = 4L,
  sort = TRUE,
  ...,
  model = x,
  polish = FALSE,
  newdata = NULL
)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- what:

  Character string indicating the object to extract. Available values
  and aliases include:

  `"profile"`

  :   Posterior class sizes and class-conditional indicator profiles. If
      distal outcomes are present, their class-conditional profiles are
      included in an `outcomes` element.

  `"classconditional"`, `"item"`, `"items"`

  :   Class-conditional indicator parameters. Gaussian indicators
      contain means and standard deviations; multinomial indicators
      contain probabilities only.

  `"outcome"`, `"outcomes"`

  :   Class-conditional distal outcome parameters.

  `"class"`, `"classes"`

  :   Average model-implied prior class probabilities, weighted by
      response-pattern weights.

  `"fullclasses"`

  :   Pattern-specific prior class probabilities.

  `"beta"`, `"coef"`, `"coefs"`

  :   Class-membership regression coefficients.

  `"posterior"`

  :   Case-specific posterior class probabilities.

  `"state"`, `"states"`

  :   Modal posterior class assignments.

  `"respconditional"`

  :   For fully multinomial measurement models, probabilities of
      latent-class membership conditional on each response category.

  `"probcat"`

  :   For fully multinomial measurement models, marginal
      response-category probabilities.

  `"data"`

  :   Processed data stored in the fitted object.

  `"measurement"`

  :   Processed indicator data.

  `"pattern"`, `"patterns"`

  :   Unique model-variable patterns and their observed weights.

  `"table"`, `"summary"`

  :   Response-pattern summary table.

  `"parameter_table"`, `"table_se"`, `"jacobian"`

  :   Parameter estimates with standard errors, the standard errors in
      model blocks, or the native dependency Jacobian. Computed on
      request.

  `"loglik_case"`

  :   Case-specific log-likelihood contributions.

  `"loglik_pattern"`

  :   Pattern-specific weighted log-likelihood contributions.

  `"loss"`, `"loglik"`, `"fit_matrix"`

  :   Optimizer loss, log-likelihood, or the complete matrix of fit
      components.

  `"classification"`

  :   Modal and proportional classification-error matrices. Rows
      represent latent classes and columns represent assigned classes.

  `"classification_error"`

  :   The measurement-stage correction used in an ML-adjusted fit. Rows
      represent latent classes and columns represent assigned classes.
      Sorting uses the measurement-stage class order on both axes.

  `"classification_error_se"`

  :   Standard errors for the cells of the correction matrix.

  `"classification_error_vcov"`

  :   Joint covariance of the correction cells, ordered by stacking the
      columns of the matrix.

  `"convergence"`

  :   Optimizer convergence information.

  `"gradient"`

  :   Gradient diagnostics.

  `"timing"`, `"elapsed"`

  :   Elapsed optimization time.

  `"initial"`

  :   Initial state probabilities by trajectory.

  `"transition"`

  :   Fitted transition probabilities. Columns are previous states and
      rows are next states. A homogeneous HMM returns its common matrix.
      With transition predictors, the matrices are grouped by trajectory
      ID and named by destination time. Supply `newdata` to evaluate the
      matrix at specific predictor values.

  `"transition_beta"`

  :   Transition logit coefficients in an array indexed by destination
      state, origin state, and predictor. The reference destination
      retains its original state identity.

  `"forward"`, `"filtered"`

  :   Filtered state probabilities conditional on the observations
      through the current time.

  `"backward"`

  :   Scaled likelihood of the future observations for each current
      state. Its value is one at a trajectory's final time. Multiplying
      it by the forward probabilities gives the smoothed probabilities.

  `"smoothed"`, `"posterior"`

  :   For a hidden Markov model, the state probabilities given all
      observations in the trajectory.

  `"posterior_transition"`

  :   Joint probabilities of adjacent states given the whole trajectory.
      Each trajectory contains one matrix per move, named by its
      destination time. Rows are next states and columns are previous
      states. A trajectory with one observation has an empty list.

  `"viterbi"`

  :   Most probable joint state sequence for each trajectory. Values are
      integer state identifiers in the fitted model.

  `"loglik_trajectory"`

  :   Unweighted observed-data log-likelihood per trajectory. In a
      temporal model, `"loglik_case"` gives the same result. The sum
      weighted by trajectory weights gives the model log-likelihood.

  Matching is case-insensitive.

- digits:

  Non-negative integer retained for compatibility with other inspection
  methods. Numeric results are returned without rounding so they can
  safely be used in subsequent computations.

- sort:

  Logical. Sort only inspection outputs by decreasing weighted posterior
  size. Defaults to TRUE. Class identities and the original reference
  class are retained, including in modal assignments.

- ...:

  Additional arguments to the generic.

- fit:

  An object of class `"llca"` returned by
  [`lca`](https://marcosjnez.github.io/latent/reference/lca.md).

- polish:

  Logical. If TRUE, print transition probabilities with a heading for
  the common matrix, the trajectory ID and observation interval, or the
  corresponding row of `newdata`. ID and time indexing, state order and
  numeric probabilities are preserved.

- newdata:

  Optional data frame for `what = "transition"`. Supply one row per set
  of transition predictors, using the variable names in the fitted
  transition formula. One row returns a matrix. Multiple rows return a
  list of matrices named by the row names of `newdata`.

- model:

  For the `"llcalist"` method, a collection containing `"llca"` and/or
  `"llca_sam"` model fits.

## Value

The object requested through `what`. See the description of `what` for
the possible return types.

## Details

Posterior probabilities and log-likelihood contributions are stored
internally by unique model-variable pattern and expanded back to the
retained observations when case-level results are requested.

Pattern weights are used when calculating average class probabilities,
posterior class sizes, and classification-error matrices. Consequently,
frequency-weighted models produce weighted inspection results.

For hidden Markov models, `"initial"` (also `"fullclasses"`),
`"forward"`, `"backward"`, `"smoothed"`, `"state"`, `"viterbi"`,
`"posterior_transition"` and their aliases return lists named by
trajectory ID, in order of first appearance. Without an ID column, the
single trajectory is named `"1"`. Each initial probability matrix has
one row. Within each trajectory, state probabilities are matrices with
times as row names, and state assignments are vectors named by time,
both in chronological order. Fitted transitions use the predictor values
at the departure visit. The destination time labels each interval's
matrix. `"classes"` averages initial state probabilities using
trajectory weights. The class sizes in `"profile"` and the default state
ordering use smoothed occupancy across all observations, with each
trajectory weight applied to its observations. `"table"` returns the
observations, marginal modal states, and smoothed probabilities in
original input row order. The modal state at each time can differ from
the Viterbi path. Use `sort = FALSE` to keep the state order from
estimation.

Gaussian item matrices are read by row name, using `"mean"` and
`"stdv"`. Multinomial item matrices are assumed to contain probabilities
in their first rows and log-probability parameters in their following
rows; only the probability rows are returned in response profiles.

## Reading an HMM trajectory

For a state \\k\\, `"forward"` returns \\P(Z_t=k\mid y\_{1:t})\\. Its
product with the scaled backward likelihood gives `"smoothed"`,
\\P(Z_t=k\mid y\_{1:T})\\. Both vectors sum to one. The entries of a
`"backward"` vector need not sum to one. A matrix from
`"posterior_transition"` contains \\P(Z_t=k,Z\_{t-1}=j\mid y\_{1:T})\\
in row \\k\\, column \\j\\. Its row sums give the smoothed probabilities
at the destination visit, and its column sums give those at the
departure visit. In a fitted `"transition"` matrix each column instead
sums to one, since the originating state is given.

## Examples

``` r
set.seed(17)
fit <- lca(datasets::Indometh, nclasses = 2L, gaussian = "conc",
           id = "Subject", time = "time",
           control = list(rstarts = 1L, cores = 1L))
smooth <- latInspect(fit, "smoothed", sort = FALSE)[["1"]]
moves <- latInspect(fit, "posterior_transition", sort = FALSE)[["1"]]
cbind(smoothed = smooth[2, ], from_transition = rowSums(moves[[1]]))
#>           smoothed from_transition
#> Class1 1.00000e+00     1.00000e+00
#> Class2 8.71516e-12     8.71516e-12
```
