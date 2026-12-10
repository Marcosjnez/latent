# LatentGold-Style Robust Variance-Covariance Matrix

Construct a sandwich covariance estimator for a fitted latent class
model.

## Usage

``` r
# S3 method for class 'llca'
robust(x, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object of class `"llca"`.

## Value

A list containing the Hessian, empirical score covariance, robust
variance-covariance matrix, standard errors, and method label.

## Details

For independent observations, let \\s_r\\ be the unweighted gradient of
one distinct response pattern, \\w_r\\ the sum of its observation
weights and \\N\\ the number of retained data rows. With unit weights,
\\N=\sum_r w_r\\. The middle matrix of the sandwich is
\$\$B=\frac{N}{N-1}\sum_r w_r s_r s_r^\top.\$\$ With inverse curvature
\\P\\, the reported free-coordinate covariance is \\P B P^\top\\. A
penalty contributes to curvature and is excluded from individual scores.
Temporal fits would require scores for independent trajectories. This
method currently covers cross-sectional observations.

## Examples

``` r
set.seed(18)
fit <- lca(data = values, nclasses = 2L, multinomial = names(values),
           control = list(rstarts = 1L, cores = 1L))
head(robust(fit)$se)
#> beta[1,2]    A[4,1]    A[4,2]    B[4,1]    B[4,2]    C[4,1] 
#> 0.2556441 1.4592615 0.2014235 0.7823221 0.2243488 0.7350952 
```
