# Rotate factor loading and covariance matrices

`lrotate` rotates the factor loading and factor covariance matrices
supplied directly or extracted from a fitted `lcfa` object using an
orthogonal, oblique, or orthoblique projection and one or more rotation
criteria.

## Usage

``` r
lrotate(fit = NULL, lambda = NULL, psi = NULL,
        projection = "oblq", rotation = "oblimin",
        se = TRUE, do.fit = TRUE, control = NULL, ..., start = NULL)
```

## Arguments

- fit:

  Optional fitted object inheriting from class `"lcfa"`.

- lambda:

  Optional loading matrix or list of loading matrices. This is an
  alternative to supplying `fit`.

- psi:

  Optional factor covariance matrix or list of factor covariance
  matrices corresponding to `lambda`. If omitted, identity matrices are
  used. This argument cannot be used together with `fit`.

- projection:

  Character string. Available projections are `"orth"`, `"oblq"`, and
  `"poblq"`. With `"oblq"` (the default), supplying a non-NULL `oblique`
  block specification through `...` selects `"poblq"` internally. If
  `oblique` is omitted or NULL, the fully oblique projection is
  retained.

- rotation:

  A criterion name, a character vector of criterion names, or a named
  list of parameter lists. Vector entries apply to the full rotated
  loading matrix by default and their losses are summed. For a named
  list, names identify the criteria (duplicate names are allowed), and
  each list contains that component's arguments, optionally including
  `items` and `factors` to select rows and columns. Missing selectors
  use all rows or columns. See Details for defaults and target
  subsetting.

- se:

  Logical. If `TRUE` and `fit` is supplied, propagate standard errors
  from the fitted `lcfa` model to the rotated parameters. Standard
  errors are not available when matrices are supplied directly.

- do.fit:

  Logical. If `TRUE`, fit the rotation. If `FALSE`, return the model
  specification. With a fitted `lcfa` input, the unrestricted
  specification used for derivative calculations is returned.

- control:

  List of optimization-control arguments.

- ...:

  Additional projection or rotation arguments shared by the components
  to which they apply. Component-specific arguments take precedence.
  Missing (or NULL) loading weights default to `1-target`, and
  covariance weights to `1-psitarget`. Explicit weights, including zero
  matrices, are preserved. Group-specific lists are supported. The
  optional `oblique` argument specifies consecutive block sizes or lists
  of factor positions; see Details for its forms and validation.

- start:

  Optional named list of starting rotation matrices. Use
  `start = list(X = diag(2L))` to start a two-factor rotation at the
  identity. For multiple groups, use the corresponding block names, for
  example `X.Pasteur`. Supplied entries apply to every start. `NA`
  entries retain their randomly generated values.

## Value

With `fit`, a `"multistep"` object retaining the source model in its
`extra` slot. With `lambda`, a `"latent"` object containing the
matrix-based rotation. Use `latInspect(result, "lambda")` and
`latInspect(result, "psi")` to retrieve the rotated loadings and factor
covariance.

## Details

A rotation chooses axes that make the loadings easier to interpret. For
example, varimax favors variation in squared loadings within each
factor. Target rotation fits a user-specified pattern by minimizing
\$\$Q=\tfrac12\sum\_{ij}\[w\_{ij}(\lambda\_{ij}-t\_{ij})\]^2.\$\$ Here
each target and weight refer to a rotated loading. A zero weight leaves
the corresponding loading unrestricted by that criterion. The fitted
response covariance stays the same as the axes change because the
loadings and the factor covariance transform together.

Parameter labels are generated from their block names, just as in the
CFA parameter constructor. Single-group labels have no group suffix, for
example `X[1,1]` and `lambda_rotated[1,1]`. Multiple groups use the
corresponding group names to keep parameter labels distinct.

Fitted objects retain the estimated factor order and signs. For a sorted
display, use
[`latInspect()`](https://marcosjnez.github.io/latent/reference/latInspect.md)
with `sort = TRUE`. Standard errors are computed in the original
coordinates.

All components are optimized simultaneously over the same rotation
matrix. With row sets \\I_s\\ and factor sets \\J_s\\, the total
criterion is \$\$Q(\Lambda,\Psi)=\sum_s
Q_s(\Lambda\_{I_s,J_s},\Psi\_{J_s,J_s}).\$\$ Only `xtarget` uses the
selected factor covariance matrix; other criteria use the loading
submatrix only. Overlapping selections are allowed and their objective,
gradient, and Hessian contributions are added. There is no automatic
rescaling or averaging of the component criteria.

`items` and `factors` accept positive integer positions, matrix
row/column names, or logical vectors of the full corresponding length.
Duplicated or empty selections are rejected. Selector order is retained.
A target or weight matrix may have full loading-matrix dimensions, in
which case it is subset automatically, or the selected submatrix's
dimensions, in which case it is used in the supplied selector order.
When both sizes coincide, it is treated as a full matrix. For `xtarget`,
the same rule applies to the principal factor submatrices of `psitarget`
and `psiweight`; `items` affects only the loading part.

Defaults are resolved independently for each component and group.
`geomin` defaults to `epsilon = 0.01`; `oblimin` defaults to
`gamma = 0`. `alpha` is an alias for oblimin's `gamma`, not a component
weight. Conflicting values supplied at the same level are rejected. The
existing required arguments of other criteria remain required, including
`k` for `cf`, `epsilon` for `lclf`, and `w` for `xtarget`. A local NULL
requests the criterion default rather than inheriting a shared value.
Group-specific selectors or parameters may be supplied as lists with one
entry per group, in the input group order.

For target criteria the loss uses squared weighted residuals. To
multiply a target loss by \\c\\, multiply its weight matrix by
\\\sqrt{c}\\. For `xtarget`, scale both weight matrices to scale the
entire term; its `w` remains the relative covariance-target weight.
Sparse selections must jointly provide a sufficiently identified
rotation for standard errors; selecting a submatrix alone does not
guarantee this.

`dataList$rotation` is a printable criterion label, while
`dataList$rotation_spec` retains the vector or named-list specification.
`modelInfo$rotation_components` records the resolved row/factor
positions and parameters for each component in each group.

Exactly one of `fit` and `lambda` must be supplied. Let \\X\\ be the
rotation matrix and let \\\Lambda_0\\, \\\Psi_0\\, and \\\alpha_0\\
denote the unrotated factor loadings, factor covariance matrix, and
factor means. The rotated quantities are
\$\$\Lambda_r=\Lambda_0X^{-T},\$\$ \$\$\Psi_r=X^T\Psi_0X,\$\$ and
\$\$\alpha_r=X^T\alpha_0.\$\$ The derived quantities
`latent_cov_rotated` and `latent_means_rotated` equal \\\Psi_r\\ and
\\\alpha_r\\, respectively, in the rotation model. For an orthogonal
projection, \\X^{-T}=X\\. If \\\Psi_0\\ is a fixed identity matrix,
\\\Psi_r\\ is computed as \\X^TX\\.

**The oblique argument.** Supply `oblique` through `...`. With
`projection = "oblq"` (the default), omitting `oblique` or setting it to
NULL allows all factors to be oblique. A non-NULL block specification
changes the effective projection to `"poblq"` before model construction,
using the same validation and manifold as an explicit
`projection = "poblq"` call. Invalid block specifications are rejected
when the rotation model is constructed, not ignored.

A numeric `oblique` vector gives the sizes of consecutive oblique
blocks. Each size must be a positive integer and their sum cannot exceed
the number of factors. For example, `oblique = c(2, 2)` specifies blocks
1–2 and 3–4. Alternatively, a list gives explicit one-based factor
positions, for example `oblique = list(c(1, 3), c(2, 4))`. Blocks must
be non-empty and disjoint, and positions must lie within the factor
range; singleton blocks are allowed. Unlisted factors are mutually
orthogonal and orthogonal to all listed blocks. The factor order,
parameter labels, and target/weight indexing are unchanged. These
constraints apply to \\X^TX\\; the formula for \\\Psi_r\\ above remains
unchanged when the input factor covariance is not the identity.

Explicit `projection = "poblq"` still requires either `oblique` or a
`constraints` matrix supplied through `...`. To use a `constraints`
matrix, select `"poblq"` explicitly. The arguments `constraints` and
`oblique` cannot be used together, and a non-NULL `oblique` is not
allowed with `projection = "orth"`.

A flat list of `oblique` position vectors specifies blocks shared by all
groups, even when its length equals the number of groups. Group-specific
blocks require an outer list with one block list per group, in input
group order: for example `list(list(c(1, 3), c(2, 4)), list(1:2, 3:4))`.
Previously used flat lists of group-specific block-size vectors must
instead be expressed as nested lists of explicit positions. A numeric
size vector shared by all groups retains its existing meaning.

When `fit` is supplied, the returned object inherits from `"multistep"`
and the fitted `lcfa` object is stored in `extra`. When matrices are
supplied directly, the returned object inherits only from `"latent"`;
sampling uncertainty is not propagated because no fitted source model is
available.

## Examples

``` r
set.seed(1)
loadings <- cbind(c(.8, .7, .6, .2, .1, .2),
                  c(.2, .1, .2, .8, .7, .6))
fit <- lrotate(lambda = loadings, projection = "oblq",
               rotation = "oblimin", se = FALSE,
               control = list(rstarts = 1L))
L <- latInspect(fit, "lambda", sort = FALSE)[[1]]
Phi <- latInspect(fit, "psi", sort = FALSE)[[1]]
# The original factors have identity covariance by default
max(abs(L %*% Phi %*% t(L) - tcrossprod(loadings)))
#> [1] 2.220446e-16

# Target the cross-loadings at zero, leaving the main loadings free
pattern <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
target_fit <- lrotate(lambda = loadings, rotation = "target",
                      target = pattern, weight = 1 - pattern, se = FALSE,
                      control = list(rstarts = 1L))
latInspect(target_fit, "lambda")
#> $lambda_rotated
#>           factor1     factor2
#> item1  0.81732912  0.01631653
#> item2  0.73396455 -0.06704803
#> item3  0.60046246  0.06645406
#> item4  0.01631655  0.81732911
#> item5 -0.06704802  0.73396455
#> item6  0.06645408  0.60046245
#> 
```
