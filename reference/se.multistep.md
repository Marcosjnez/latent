# Standard Errors for Multistep Latent Models

Compute standard errors for deterministic multistep estimators by
propagating the joint variance-covariance matrix of parameters estimated
in previous steps.

## Usage

``` r
# S3 method for class 'multistep'
se(x, type = NULL, parameters = NULL, digits = 4L, ..., fit = x)

# S3 method for class 'multistep_lcfa'
se(x, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- type:

  Optional compatibility argument. If supplied, it is validated but does
  not replace the sample-statistic covariance method selected when the
  multistep object was fitted.

- parameters:

  Optional parameter specification identifying the parameters or
  transformed parameters for which standard errors should be returned.
  If `NULL`, the parameter structures of the top-level model are used.

- digits:

  Non-negative integer specifying the number of decimal places used in
  formatted parameter tables. If `NULL`, values are not rounded.

- ...:

  Additional arguments reserved for future multistep methods.

- fit:

  A fitted object inheriting from class `"multistep"`.

## Value

A list containing parameter tables, standard errors, the selected
variance-covariance matrix, the final joint variance-covariance matrix,
and the Hessian and cross-derivative matrices used in the final step.

## Details

A multistep estimator is deterministic conditional on the parameter
estimates passed from preceding steps. Consequently, no inverse-Hessian
variance is added for the new step. A saved joint covariance from an
earlier fit is reused, including its cross-covariances. Additional
source covariance blocks are matched by parameter label. Separate blocks
are treated as uncorrelated unless a joint block supplies their
cross-covariances.

Let \\A\\ be the joint variance-covariance matrix of parameters
estimated in all preceding steps, \\P_2\\ the inverse-Hessian operator
for parameters estimated in the current step, and \\C\\ the
cross-Hessian between preceding and current parameters in the
corresponding unrestricted model. The covariance matrix is enlarged at
every step as \$\$ V = \begin{pmatrix} A & -A C P_2 \\ -P_2^\top C^\top
A & P_2 C^\top A C P_2^\top \end{pmatrix}. \$\$

By default, \\P_2=H_2^{-1}\\. If the current-step control contains
`se_method = "KKT"` and active equality constraints are available,
\\P_2\\ is the parameter block of the inverse KKT matrix. With
`se_method = "RH"`, the inverse in tangent coordinates is mapped back to
the free-coordinate layout.

The reported covariance is taken from a saved matching block or obtained
by applying the Jacobian of the requested outputs to the joint
covariance.

For fitted rotation models, the requested `table` and `table_se` retain
the complete estimate structure: rotated loadings, factor covariances,
and factor means followed by the source model's remaining parameter
blocks, including `theta` and `nu`. The returned `se` and `VCOV`
components still correspond to the parameters requested by the caller.

## Examples

``` r
set.seed(1010)
items <- HolzingerSwineford1939[paste0("x", 1:6)]
fit <- lefa(data = items, nfactors = 2L, estimator = "uls",
            meanstructure = FALSE, std.ov = TRUE, std.lv = TRUE,
            rotation = "oblimin", projection = "oblq",
            control.rotation = list(se_method = "KKT", rstarts = 1L),
            se = TRUE)
result <- se(fit)
head(result$se)
#> lambda_rotated[1,1] lambda_rotated[2,1] lambda_rotated[3,1] lambda_rotated[4,1] 
#>          0.08076285          0.07223683          0.07151816          0.03735424 
#> lambda_rotated[5,1] lambda_rotated[6,1] 
#>          0.02604860          0.03888498 
dim(result$joint_vcov)  # Includes extraction and rotation coordinates
#> [1] 22 22
```
