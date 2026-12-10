# Fit indices for latent class models

Computes likelihood-based fit indices, classification measures, and
entropy for a fitted latent class model or for a list of fitted latent
class models.

## Usage

``` r
# S3 method for class 'llca'
getfit(x, digits = 4L, ..., model = x)

# S3 method for class 'llcalist'
getfit(x, digits = 4L, ..., model = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- digits:

  Integer giving the number of decimal places used to round the output.
  Use `NULL` to return the unrounded values.

- ...:

  Additional arguments to the generic.

- model:

  An object of class `"llcalist"` containing fitted `"llca"` or
  `"llca_sam"` objects.

## Value

For an object of class `"llca"`, a named numeric vector of class
`"getfit.llca"` containing:

- nclasses:

  Number of latent classes.

- npar:

  Number of freely estimated model parameters.

- nobs:

  Number of observations used in estimation.

- loglik:

  Model log-likelihood.

- penalized_loglik:

  Penalized log-likelihood, when penalization is active.

- L2:

  Likelihood-ratio statistic for a fully multinomial model.

- dof:

  Degrees of freedom associated with `L2`.

- pvalue:

  P-value associated with `L2`.

- AIC:

  Akaike information criterion.

- BIC:

  Bayesian information criterion.

- AIC3:

  AIC using a penalty of three per parameter.

- CAIC:

  Consistent Akaike information criterion.

- KIC:

  Kullback information criterion.

- SABIC:

  Sample-size-adjusted BIC.

- ICL:

  Integrated classification likelihood.

- AICp, BICp, AIC3p, CAICp, KICp, SABICp, ICLp:

  Penalized versions of the corresponding indices, returned only when
  penalization is active.

- R2_entropy:

  Entropy-based pseudo-\\R^2\\.

For an object of class `"llcalist"`, a list of class `"getfit.llcalist"`
with one vector of fit indices per model.

## Details

For a single `"llca"` model, `getfit()` returns the number of classes,
model parameters, and observations; the log-likelihood; information
criteria; the integrated classification likelihood; and entropy-based
pseudo-\\R^2\\.

The likelihood-ratio statistic \\L^2\\, its degrees of freedom, and its
p-value use complete multinomial responses, comparing frequencies within
each observed covariate pattern. The response-pattern test is
unavailable with missing responses or Gaussian variables. Posterior
entropy and the classification contribution to ICL use the fitted
response-pattern weights.

For hidden Markov models, information criteria use the trajectory
log-likelihoods and the total number of observations across
trajectories. The response-pattern test, its degrees of freedom and
p-value, the classification likelihood, and entropy-based pseudo-\\R^2\\
are returned as `NA`.

When penalization is active, the output also contains the penalized
log-likelihood and the corresponding penalized information criteria. The
attribute `"penalized"` indicates whether these additional indices are
present.

For an `"llcalist"` object, the indices are collected in a named list
with one element per fitted model.

## Interpretation

Let \\\ell\\ be the observed-data log likelihood, \\p\\ the number of
free parameters and \\n\\ the fitted observation count. The criteria
\\\mathrm{AIC}=-2\ell+2p\\ and \\\mathrm{BIC}=-2\ell+p\log n\\ favor
smaller values when comparing models of the same observations. For
ordinary latent class models the package reports ICL on a log-likelihood
scale, \$\$\mathrm{ICL}=-\mathrm{BIC}+2\sum_i w_i\log(\max_k
r\_{ik}),\$\$ Here \\r\_{ik}\\ is the fitted posterior probability.
Larger ICL values are preferred under this sign convention.
Entropy-based \\R^2\\ is one minus the weighted mean posterior entropy
divided by the entropy of the average prior class proportions.
Concentrated posteriors give values near one.

## References

Akaike, H. (1974). A New Look at the Statistical Model Identification.
*In: Parzen, E., Tanabe, K., Kitagawa, G. (eds) Selected Papers of
Hirotugu Akaike. Springer Series in Statistics. Springer, New York, NY.*
https://doi.org/10.1007/978-1-4612-1694-0_16

## Examples

``` r
set.seed(17)
fits <- lca(gss82, nclasses = 1:2,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
#> [1] "Model nclasses=1"
#> [1] "Model nclasses=2"
lapply(getfit(fits), function(x) x[c("loglik", "AIC", "BIC", "ICL")])
#> $`nclasses=1`
#>    loglik       AIC       BIC       ICL 
#> -4054.811  8121.622  8154.052 -8154.052 
#> 
#> $`nclasses=2`
#>    loglik       AIC       BIC       ICL 
#> -3940.668  7907.337  7977.600 -8261.349 
#> 
```
