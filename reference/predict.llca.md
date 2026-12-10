# Predict latent class membership probabilities

`predict.llca()` returns prior latent class membership probabilities
implied by the fitted class-membership model. Predictions depend only on
the covariates and the estimated `beta` coefficients. Measurement
indicators and distal outcomes are not used.

`predict.llcalist()` applies the prediction method to collections of
latent class models. When the object contains named measurement and
structural fits, only predictions from the structural fit are returned.

## Usage

``` r
# S3 method for class 'llca'
predict(object, new = newdata, ..., model = object, newdata = NULL)

# S3 method for class 'llcalist'
predict(object, new = newdata, ..., model = object, newdata = NULL)
```

## Arguments

- object:

  Fitted model or collection of fitted models passed to the method.

- new:

  Optional `data.frame` or matrix containing new values for all
  covariates used in the fitted model. Column names must match the
  original covariate names. When `NULL`, predictions are computed for
  the data used to fit the model. For a model without covariates, `new`
  only determines the number and row names of the returned predictions.

- ...:

  Additional arguments. Currently not used.

- model:

  A fitted object of class `"llca"` or `"llcalist"`.

- newdata:

  Alias for `new`, following the usual
  [`predict()`](https://rdrr.io/r/stats/predict.html) convention.

## Value

For an `"llca"` object, a `data.frame` containing the non-intercept
columns of the prediction design matrix, followed by one latent class
probability column per class. If the model has no covariates, only the
class probability columns are returned.

For an `"llcalist"`, a single `data.frame` is returned when only one
relevant structural model is present. Otherwise, a list of prediction
`data.frame`s is returned with class `"predict.llcalist"`.

## Details

Compute latent class membership probabilities from a fitted latent class
model, using the class-membership regression coefficients and, when
present, observed covariates.

For models with covariates, the method reconstructs the design matrix
using the variable types and factor levels from the fitted data. Its
columns are then matched to the design matrix used during estimation
before calculating the linear predictors and applying the softmax
transformation.

For models without covariates, the fitted latent class probabilities are
unconditional. The same probability vector is returned for every
original observation, or for every row of `new` when new data are
supplied.

The returned predictions are prior class-membership probabilities based
only on the class-membership model. They are different from posterior
class probabilities, which also condition on the observed indicators and
can be obtained with `latInspect(model, what = "posterior")`.

For hidden Markov models, predictions are initial state probabilities.
Each row of `new` supplies the covariates at the start of one
trajectory. For a transition regression, use
`latInspect(model, "transition", newdata = data.frame(age11 = 5))` to
predict the transition matrix for the supplied predictor values.

For an `"llcalist"` containing named measurement and structural fits,
the measurement fit is skipped. For other collections containing both
models with and without covariates, only models with covariates are
retained. For class-enumeration objects, predictions are returned for
every relevant fitted model.

With design row \\x\\ and class coefficients \\\beta_k\\, the predicted
probability is \$\$\frac{\exp(x^\top\beta_k)}{\sum_j
\exp(x^\top\beta_j)}.\$\$ The first class has zero coefficients in the
original fitting order.

## Examples

``` r
set.seed(17)
fit <- lca(iris, nclasses = 2L, gaussian = "Petal.Length",
           covariates = "Sepal.Width", adjustment = "none",
           control = list(rstarts = 1L, cores = 1L))
predict(fit, newdata = data.frame(Sepal.Width = c(2.5, 3.5)))
#>   Sepal.Width     Class1    Class2
#> 1         2.5 0.02580092 0.9741991
#> 2         3.5 0.72915927 0.2708407
```
