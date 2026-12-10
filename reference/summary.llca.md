# Summary of a Latent Class Model

Print optimization information, likelihood-based fit indices, and the
estimated latent class profile of a fitted latent class model.

## Usage

``` r
# S3 method for class 'llca'
summary(object, digits = 3L, ..., fit = object)

# S3 method for class 'llcalist'
summary(object, digits = 3L, ..., model = object)
```

## Arguments

- object:

  Fitted model or collection of fitted models passed to the method.

- digits:

  Non-negative integer giving the number of decimal places used in
  printed numeric results.

- ...:

  Additional arguments reserved for future summary options.

- fit:

  A fitted object inheriting from class `"llca"`.

- model:

  For the `"llcalist"` method, a collection of fitted `"llca"` models.

## Value

The latent class profile returned by
`latInspect(fit, what = "profile")`, invisibly.

## Details

For an ordinary model each reported class size is the weighted mean of
the individual posterior probabilities for that class. In a hidden
Markov model it is the average smoothed state probability across visits,
with the trajectory weight applied to each visit. A reported Gaussian
standard deviation describes within-class dispersion of the indicator.

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
profile <- summary(fit)   # Print the summary and retain its profile
#> latent 0.1.0 converged after 43 iterations
#> 
#>   Estimator                                     Penalized maximum likelihood
#>   Optimization method                           lbfgs
#>   Number of model parameters                    13
#>   Number of observations                        1644
#>   Number of response patterns                   33
#>   Number of possible patterns                   35
#> 
#> Model fit:
#> ------------------------------------------------------------------------
#>   Log-likelihood                                -3940.668
#>   Penalized log-likelihood                      -3945.117
#>   Likelihood-ratio statistic                    129.184
#>   Degrees of freedom                            22
#>   P-value                                       0.000
#>   AIC                                           7907.336
#>   BIC                                           7977.600
#>   Sample-size-adjusted BIC                      7936.301
#>   Integrated classification likelihood          -8261.349
#>   Entropy R-squared                             0.579
#> 
#> Latent class profile:
#> ------------------------------------------------------------------------
#> $class_size
#> P(Class1|data) P(Class2|data) 
#>          0.807          0.193 
#> 
#> $indicators
#> $indicators$PURPOSE
#>                           Class1 Class2
#> prob(GOOD PURPOSE)        0.8969  0.208
#> prob(DEPENDS)             0.0575  0.204
#> prob(WASTE OF TIME AND $) 0.0457  0.588
#> 
#> $indicators$ACCURACY
#>                   Class1 Class2
#> prob(mostly true)  0.624 0.0262
#> prob(not true)     0.376 0.9738
#> 
#> $indicators$UNDERSTA
#>                 Class1 Class2
#> prob(Good)       0.801  0.729
#> prob(Fair/Poor)  0.199  0.271
#> 
#> $indicators$COOPERAT
#>                         Class1 Class2
#> prob(interested)        0.8630  0.652
#> prob(cooperative)       0.1190  0.246
#> prob(Impatient,Hostile) 0.0179  0.102
#> 
#> 
#> $dependencies
#> $dependencies$gaussian
#> named list()
#> 
#> $dependencies$multinomial
#> named list()
#> 
#> 
names(profile)
#> [1] "class_size"   "indicators"   "dependencies"
```
