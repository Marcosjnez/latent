# Information Variance-Covariance Matrix for Latent Models

Compute the variance-covariance matrix of the freely estimated
parameters of a fitted latent-variable model.

## Usage

``` r
# S3 method for class 'latent'
information(x, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A list containing the Hessian, variance-covariance matrix, standard
errors, and covariance-method metadata. Multistep and multistage fits
also return the propagation matrices and joint covariance matrix.

## Details

Multistep and multistage models propagate the joint covariance from
preceding fits. Stochastic stages also include their conditional
sampling covariance. Source estimators such as
[`lmean()`](https://marcosjnez.github.io/latent/reference/lmean.md),
[`lpearson()`](https://marcosjnez.github.io/latent/reference/lpearson.md),
[`lpoly()`](https://marcosjnez.github.io/latent/reference/lpoly.md),
[`lyule()`](https://marcosjnez.github.io/latent/reference/lyule.md), and
[`lmvnorm()`](https://marcosjnez.github.io/latent/reference/lmvnorm.md)
use their analytic information covariance. Remaining latent models use
the inverse Hessian.

If `fit@modelInfo$control_optimizer$se_method = "KKT"`, the covariance
of the freely estimated parameters is obtained from the parameter block
of the inverse bordered KKT matrix. The upper-left block is the Hessian
of the Lagrangian, including the second derivatives of active
constraints. When no active constraint is found, the ordinary Hessian
inverse is used.

For ordinary CFA maximum-likelihood models, the Hessian is evaluated
with the corresponding `cfa_ml` estimator because `cfa_fml` represents
the fitted discrepancy function rather than the information contribution
used for the covariance matrix. Conditional ML models use the observed
Hessian of the fixed-predictor log-likelihood, summed across missingness
patterns. Conditional ULS and DWLS propagate the full sampling
covariance of the conditional moments through the estimating equations,
including covariances between slopes, thresholds or intercepts, and
residual association statistics.
