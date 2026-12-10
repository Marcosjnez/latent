# Fitted Latent Class Membership Probabilities

`fitted.llca()` returns the fitted latent class membership probabilities
for the observations retained in an `"llca"` model. These probabilities
depend on the class-membership regression model and its covariates, but
not on the observed indicator responses.

## Usage

``` r
# S3 method for class 'llca'
fitted(object, ...)
```

## Arguments

- object:

  A fitted object of class `"llca"`.

- ...:

  Additional arguments. They are currently ignored.

## Value

A numeric matrix with one row per retained subject and one column per
latent class. Row names correspond to the retained observations and
column names identify the latent classes.

## Details

Extract fitted prior latent class membership probabilities for the
subjects used to estimate a latent class model.

The returned values are the prior class-membership probabilities \\P(C_i
= c \mid x_i)\\. They should not be confused with posterior
probabilities, which additionally condition on the observed indicator
responses and can be obtained with
`latInspect(object, what = "posterior")`.

Class probabilities are stored internally for the unique response and
covariate patterns. This method expands them back to the subject level
using the mapping stored in the fitted object. Consequently, the number
and order of rows correspond to the observations retained in
`object@dataList$data`. Observations removed before estimation because
of missing covariates are not included.

If the model has no covariates, every subject receives the same vector
of estimated class proportions.

For hidden Markov models, each row contains the initial state
probabilities for one trajectory, in order of first appearance in the
input data.

## See also

[`predict.llca`](https://marcosjnez.github.io/latent/reference/predict.llca.md),
[`latInspect`](https://marcosjnez.github.io/latent/reference/latInspect.md)

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
head(fitted(fit))
#>      Class1    Class2
#> 1 0.8072454 0.1927546
#> 2 0.8072454 0.1927546
#> 3 0.8072454 0.1927546
#> 4 0.8072454 0.1927546
#> 5 0.8072454 0.1927546
#> 6 0.8072454 0.1927546
head(latInspect(fit, "posterior", sort = FALSE))
#>   P(Class1|data) P(Class2|data)
#> 1     0.99565374    0.004346263
#> 2     0.06243362    0.937566376
#> 3     0.91032319    0.089676806
#> 4     0.91032319    0.089676806
#> 5     0.73321826    0.266781742
#> 6     0.91032319    0.089676806
```
