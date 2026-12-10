# Standard Errors for Multistage Latent Models

Compute standard errors for a multistage latent model by propagating the
joint variance-covariance matrix of parameters estimated in previous
stages.

## Usage

``` r
# S3 method for class 'multistage'
se(x, type = "information", parameters = NULL, digits = 4L, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Character string specifying the covariance estimator used at each
  estimation stage. Available options are `"information"` and
  `"robust"`.

- parameters:

  Optional parameter specification identifying the parameters or
  transformed parameters for which standard errors should be returned.
  If `NULL`, the reported parameter blocks corresponding to the
  top-level model's estimated structures are used.

- digits:

  Non-negative integer specifying the number of decimal places used in
  the formatted parameter tables. If `NULL`, values are not rounded.

- ...:

  Additional arguments reserved for future extensions.

- fit:

  A fitted object inheriting from class `"multistage"`.

## Value

A list containing the formatted estimates and standard errors,
variance-covariance matrix, Hessian of the top-level estimated
parameters, final propagation matrix `B`, cross-Hessian `C`, and the
final joint variance-covariance matrix before propagation to transformed
parameters.

## Details

Previous fitted models are obtained from the `extra` slot. The sequence
of models is ordered from the ultimate ancestor to the top-level model
and processed in order. A saved joint covariance for the same inference
method supplies all earlier variances and cross-stage covariances.

Let \\A\\ be the joint variance-covariance matrix of the parameters
fixed from previous stages, \\P_2\\ the inverse-Hessian operator of the
parameters estimated in the current stage, \\C\\ the cross-Hessian
between previous-stage and current-stage parameters obtained from the
corresponding unrestricted model, and \\V_2\\ the conditional
variance-covariance matrix of the current-stage estimator. At each stage
the joint covariance matrix is enlarged as \$\$ V = \begin{pmatrix} A &
-A C P_2 \\ -P_2^\top C^\top A & V_2 + P_2 C^\top A C P_2^\top
\end{pmatrix}. \$\$

By default, \\P_2=H_2^{-1}\\. If the current-stage control contains
`se_method = "KKT"` and active equality constraints are available,
\\P_2\\ is the parameter block of the inverse KKT matrix. With
`se_method = "RH"`, the inverse in tangent coordinates is mapped back to
the free-coordinate layout.

If `type = "robust"`, robust covariance matrices are used for \\V_2\\
whenever a class-specific robust method is available. The ordinary
objective Hessian and, when requested, its KKT-constrained inverse
operator are still used for propagation of uncertainty between
estimation stages.

For ML-adjusted latent class models the measurement model, estimated
classification probabilities and structural model share the same people.
Both inference types use their joint empirical score covariance.
Proportional assignments also contribute through the derivatives of the
fractional weights. For modal assignments the derivatives hold the
winning classes fixed. Here \\B\\ is the covariance of the effective
structural scores after propagation from the earlier steps.

## Examples

``` r
set.seed(367)
x <- rnorm(400)
group <- rbinom(400, 1, plogis(0.8 * x))
d <- data.frame(x, y1 = rnorm(400, 2 * group - 1, 0.55),
                y2 = rnorm(400, 1.3 * group - 0.4, 0.65))
items <- c("y1", "y2")
ctrl <- list(cores = 1L, rstarts = 1L)
first <- lca(d, 2L, gaussian = items, penalties = FALSE, control = ctrl)
second <- lca(d, 2L, gaussian = items, covariates = "x", model = first,
              adjustment = "none", penalties = FALSE, control = ctrl)
result <- se(second)
result$se
#>  beta[1,1]  beta[2,1]  beta[1,2]  beta[2,2]    y1[1,1]    y1[2,1]    y1[3,1] 
#> 0.00000000 0.00000000 0.11247141 0.12174350 0.04211742 0.03096114 0.03511056 
#>    y1[4,1]    y1[1,2]    y1[2,2]    y1[3,2]    y1[4,2]    y2[1,1]    y2[2,1] 
#> 0.10920846 0.04201886 0.03166578 0.03425814 0.11707836 0.04526020 0.03234812 
#>    y2[3,1]    y2[4,1]    y2[1,2]    y2[2,2]    y2[3,2]    y2[4,2] 
#> 0.04054136 0.10324279 0.04634119 0.03322413 0.04132484 0.10684544 
dim(result$C)  # Previous coordinates by current coordinates
#> [1] 8 2
```
