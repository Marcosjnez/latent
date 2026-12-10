# 

# Transformations and the chain rule

A transformation takes already available model quantities and writes a
new one. It can be as small as a logarithm or as large as a multivariate
log density for each component of a mixture. The five derivative methods
below have the same meaning in each file. The concrete pages use the
matrix expressions appropriate to their inputs.

### Scalar and vector operations

| Operation | Components |
|----|----|
| Change scale | [Identity](https://marcosjnez.github.io/latent/articles/transformations/identity.md), [logarithm](https://marcosjnez.github.io/latent/articles/transformations/logarithm.md), [exponential](https://marcosjnez.github.io/latent/articles/transformations/exponential.md), [square](https://marcosjnez.github.io/latent/articles/transformations/square_vector.md), [square root](https://marcosjnez.github.io/latent/articles/transformations/sqrt_vector.md) |
| Assemble ordered values or sums | [Positive increasing values](https://marcosjnez.github.io/latent/articles/transformations/pos_incrsng.md), [sum of vectors](https://marcosjnez.github.io/latent/articles/transformations/sum_vectors.md) |
| From predictors to classes | [Linear predictors](https://marcosjnez.github.io/latent/articles/transformations/column_space.md), [softmax](https://marcosjnez.github.io/latent/articles/transformations/softmax.md), [categorical log probabilities](https://marcosjnez.github.io/latent/articles/transformations/multinomial.md), [classification-error probabilities](https://marcosjnez.github.io/latent/articles/transformations/classification_error.md) |
| Distributions | [Univariate Gaussian log densities](https://marcosjnez.github.io/latent/articles/transformations/normal.md), [multivariate Gaussian log densities](https://marcosjnez.github.io/latent/articles/transformations/mvnormal.md) |
| Unregistered header | [dbeta](https://marcosjnez.github.io/latent/articles/transformations/dbeta.md), whose implemented value is a Gaussian log density |

### Matrix algebra

| Operation | Components |
|----|----|
| Products | [Matrix times vector](https://marcosjnez.github.io/latent/articles/transformations/matrix_vector.md), [$`XY`$](https://marcosjnez.github.io/latent/articles/transformations/XY.md), [$`X^\top Y`$](https://marcosjnez.github.io/latent/articles/transformations/XtY.md), [$`XY^\top`$](https://marcosjnez.github.io/latent/articles/transformations/XYt.md), [$`XYz`$](https://marcosjnez.github.io/latent/articles/transformations/XYz.md) |
| Quadratic products | [$`X^\top X`$](https://marcosjnez.github.io/latent/articles/transformations/crossprod.md), [$`X^\top YX`$](https://marcosjnez.github.io/latent/articles/transformations/XtYX.md), [$`XYX^\top`$](https://marcosjnez.github.io/latent/articles/transformations/XYXt.md) |
| Inverse and structural effects | [Matrix inverse](https://marcosjnez.github.io/latent/articles/transformations/matrix_inverse.md), [inverse of identity minus a matrix](https://marcosjnez.github.io/latent/articles/transformations/inverse_of_I_minusX.md), [structural solve for a vector](https://marcosjnez.github.io/latent/articles/transformations/invAx.md), [structural solve for a covariance](https://marcosjnez.github.io/latent/articles/transformations/invA_X_invAt.md) |
| Covariance coordinates | [Sparse Cholesky](https://marcosjnez.github.io/latent/articles/transformations/LLt.md), [covariance to correlation](https://marcosjnez.github.io/latent/articles/transformations/cov2cor.md) |

### Factor and ordinal models

| Operation | Components |
|----|----|
| Implied model quantities | [Factor-model covariance](https://marcosjnez.github.io/latent/articles/transformations/sem_cov_model.md), [factor-model means](https://marcosjnez.github.io/latent/articles/transformations/sem_means_model.md) |
| Ordinal scales and reported effects | [Residual variances under delta parameterization](https://marcosjnez.github.io/latent/articles/transformations/deltaparam.md), [standardized thresholds](https://marcosjnez.github.io/latent/articles/transformations/tau_param.md), [standardized slopes](https://marcosjnez.github.io/latent/articles/transformations/standardize_slopes.md) |

### The five local methods

Write $`y=t(x)`$, and let $`J=Dt(x)`$. A dot denotes the change along
one specified input direction. Let $`b`$ be the incoming derivative of
the loss with respect to the output, and $`\dot b`$ its change.

| Method | Local operation |
|----|----|
| `transform` | Compute $`y=t(x)`$. |
| `update_grad` | Add $`J^\top b`$ to the input gradient. |
| `dtransform` | Compute $`\dot y=J\dot x`$. |
| `update_dgrad` | Add $`J^\top\dot b+(DJ(x)[\dot x])^\top b`$ to the input directional gradient. |
| `jacobian` | Form the matrix for the linear map $`\dot x\mapsto\dot y`$, using column-major order for matrices. |

For a matrix-valued problem, the transpose here means the adjoint under
the Frobenius inner product. For example, with $`y=Ax`$ and fixed $`A`$,
the formulas reduce to $`A\dot x`$, $`A^\top b`$ and $`A^\top\dot b`$.
When $`A`$ is itself estimated, the second-order rule also
differentiates $`A^\top b`$ with respect to $`A`$.

A symmetric matrix can store its two off-diagonal entries under the same
label. The helper `set_matrix_output` records which entries a later
assignment overwrites. When a component uses `matrix_output_gradient`,
only the last copy receives the incoming gradient. Conversely, when the
same **input** supplies two entries, both derivative contributions
belong to that input. The [factor-model
covariance](https://marcosjnez.github.io/latent/articles/transformations/sem_cov_model.md)
illustrates both sides of this bookkeeping.

### How nodes are composed

`src/transformations/transformations.h` holds the factory and the
product methods. `transform` starts by copying the free coordinates to
their workspace positions. It then visits nodes in the order specified
by the model. `dtransform` clears the directional workspace, seeds it
with the requested free direction and follows the same order.
`update_grad` and `update_dgrad` traverse the nodes in reverse and
extract the free-coordinate entries after all contributions have
arrived.

For the product `jacobian`, start with coordinate identity rows. At a
node with input rows $`D_{\mathrm{in}}`$ and local Jacobian $`J`$,
upstream derivatives of its outputs are $`J D_{\mathrm{in}}`$. The
workspace also keeps a unit diagonal for each coordinate, including
intermediates, so its full square matrix describes dependencies between
model quantities. Select the output rows and the free input columns to
obtain the usual rectangular model Jacobian. When requesting a submatrix
through `jacobian(fit, parameters = ...)`, include both sets of labels.

`update_vcov` uses the local Jacobians in forward order. It updates the
covariance of every new output and its cross-covariance with earlier
available quantities. `dconstraints` gathers derivatives contributed by
the nodes implementing constraints. `outcomes` collects component
outputs, often a local Jacobian. The
[pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md)
works through the gradient and Hessian passes, and the [uncertainty
chapter](https://marcosjnez.github.io/latent/articles/vcov.md) works
through covariance propagation.
