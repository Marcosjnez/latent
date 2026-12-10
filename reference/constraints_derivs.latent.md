# Constraint Derivatives for Latent Models

Some manifolds and parameter transformations imply constraints. For
example, parameters on a unit manifold have unit norm and probabilities
produced by a softmax transformation sum to one.
`constraints_derivs.latent()` extracts the first and second derivatives
associated with such constraints for selected transformed parameters.

## Usage

``` r
# S3 method for class 'latent'
constraints_derivs(x, parameters = NULL, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- parameters:

  Labels of the coordinates to inspect. Use names from the model's
  `transparameters_labels` vector. The default selects the free
  estimation coordinates.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"latent"`.

## Value

A list with two sparse matrices:

- `dconstr`:

  Rows correspond to selected transformed parameters and columns
  correspond to constraints.

- `d2constr`:

  A block-diagonal matrix containing one square constraint Hessian per
  constraint, in the same order as the columns of `dconstr`.

## Details

Compute first and second derivatives of manifold- and
transformation-induced constraints for selected parameters of a fitted
latent variable model.

Only transformations on which the requested parameters depend are
evaluated. Manifold constraints are always evaluated. Transformations
and manifolds that do not impose an explicit constraint do not
contribute a constraint column.

If \\p\\ parameters and \\m\\ constraints are selected, `d2constr` has
dimension \\pm\\ by \\pm\\. Its \\j\\-th \\p\\ by \\p\\ diagonal block
is the Hessian of constraint \\j\\.

For a unit vector the constraint \\c(x)=x^\top x-1\\ has gradient \\2x\\
and Hessian \\2I\\. For probabilities constrained to sum to one, the
gradient in probability coordinates is a vector of ones and the
constraint Hessian is zero. Constraints are expressed in the coordinates
used by the particular manifold or transformation.

## See also

[`constraints_derivs`](https://marcosjnez.github.io/latent/reference/constraints_derivs.md),
[`jacobian.latent`](https://marcosjnez.github.io/latent/reference/jacobian.latent.md),
[`vcov.latent`](https://marcosjnez.github.io/latent/reference/vcov.latent.md)

## Examples

``` r
set.seed(18)
fit <- lca(data = values, nclasses = 2L, multinomial = names(values),
           control = list(rstarts = 1L, cores = 1L))
labels <- fit@modelInfo$trans$class
constraints <- constraints_derivs(fit, parameters = labels)
dim(constraints$dconstr)
#> [1] 32 46
```
