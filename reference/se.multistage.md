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
  If `NULL`, the freely estimated parameters of the top-level model are
  used.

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
\\P_2\\ is the parameter block of the inverse KKT matrix.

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
