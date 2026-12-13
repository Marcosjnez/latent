# 

# Transformations and the chain rule

A transformation takes already available model quantities and writes a
new one. It can be as small as a logarithm or as large as a multivariate
log density for each component of a mixture. The five local methods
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
| Products | [Matrix times vector](https://marcosjnez.github.io/latent/articles/transformations/matrix_vector.md), [\\XY\\](https://marcosjnez.github.io/latent/articles/transformations/XY.md), [\\X^\top Y\\](https://marcosjnez.github.io/latent/articles/transformations/XtY.md), [\\XY^\top\\](https://marcosjnez.github.io/latent/articles/transformations/XYt.md), [\\XYz\\](https://marcosjnez.github.io/latent/articles/transformations/XYz.md) |
| Quadratic products | [\\X^\top X\\](https://marcosjnez.github.io/latent/articles/transformations/crossprod.md), [\\X^\top YX\\](https://marcosjnez.github.io/latent/articles/transformations/XtYX.md), [\\XYX^\top\\](https://marcosjnez.github.io/latent/articles/transformations/XYXt.md) |
| Inverse and structural effects | [Matrix inverse](https://marcosjnez.github.io/latent/articles/transformations/matrix_inverse.md), [inverse of identity minus a matrix](https://marcosjnez.github.io/latent/articles/transformations/inverse_of_I_minusX.md), [structural solve for a vector](https://marcosjnez.github.io/latent/articles/transformations/invAx.md), [structural solve for a covariance](https://marcosjnez.github.io/latent/articles/transformations/invA_X_invAt.md) |
| Covariance coordinates | [Sparse Cholesky](https://marcosjnez.github.io/latent/articles/transformations/LLt.md), [covariance to correlation](https://marcosjnez.github.io/latent/articles/transformations/cov2cor.md) |

### Factor and ordinal models

| Operation | Components |
|----|----|
| Implied model quantities | [Factor-model covariance](https://marcosjnez.github.io/latent/articles/transformations/sem_cov_model.md), [factor-model means](https://marcosjnez.github.io/latent/articles/transformations/sem_means_model.md) |
| Ordinal scales and reported effects | [Residual variances under delta parameterization](https://marcosjnez.github.io/latent/articles/transformations/deltaparam.md), [standardized thresholds](https://marcosjnez.github.io/latent/articles/transformations/tau_param.md), [standardized slopes](https://marcosjnez.github.io/latent/articles/transformations/standardize_slopes.md) |

### Notation

Write \\x\\ for the input and \\y\\ for the output. A dot denotes the
change along one specified input direction. Let \\g\\ be the incoming
derivative of the loss with respect to the output, and \\\dot g\\ its
change. We write \\b\\ for the contribution to the input gradient. For
matrix gradients the corresponding letters are \\G\\ and \\B\\.

### transform

\\ y = t(x). \\

A transformation computes a new quantity at the current inputs. For
example, with a fixed design matrix \\A\\, a vector of coefficients
\\x\\ gives the predictions \\y=Ax\\.

### update_grad

\\ b = J^\top g,\qquad J = Dt(x). \\

Add \\b\\ to the input gradient. In the example \\b=A^\top g\\. For a
matrix-valued problem, the transpose here means the adjoint under the
Frobenius inner product.

### dtransforms

\\ \dot y = J\dot x. \\

This operation is called `dtransform` in the C++ headers. It propagates
the direction through the transformation. For the predictions \\\dot
y=A\dot x\\.

### update_dgrad

\\ \begin{aligned} \dot b &= J^\top\dot g+\dot J^\top g,\\ \dot J &=
DJ(x)\[\dot x\]. \end{aligned} \\

Add \\\dot b\\ to the input directional gradient. With fixed \\A\\ this
reduces to \\A^\top\dot g\\. When \\A\\ is itself estimated,
differentiating \\A^\top g\\ also gives the term \\\dot A^\top g\\.

### jacobian

\\ J\_{ij} = \frac{\partial y_i}{\partial x_j}. \\

Form the matrix that maps \\\dot x\\ to \\\dot y\\. For matrix inputs
and outputs, stack the entries by columns.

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
node with input rows \\D\_{\mathrm{in}}\\ and local Jacobian \\J\\, the
derivatives of its outputs with respect to the free parameters are

\\ D\_{\mathrm{out}} = J D\_{\mathrm{in}}. \\

The workspace also keeps a unit diagonal for each coordinate, including
intermediates, so its full square matrix describes dependencies between
model quantities. Select the output rows and the free input columns to
obtain the usual rectangular model Jacobian. When requesting a submatrix
through `jacobian(fit, parameters = ...)`, include both sets of labels.

### update_vcov

For each new output \\y=t(x)\\, propagate uncertainty from its inputs
\\x\\ and retain the cross-covariance with the earlier quantities \\z\\
that remain in the workspace. The first-order covariance updates are

\\ \begin{aligned} V\_{yy} &= J V\_{xx} J^\top,\\ V\_{yz} &= J
V\_{xz},\\ V\_{zy} &= V\_{yz}^\top. \end{aligned} \\

The product applies these updates in forward order. The [fitting
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md)
works through the gradient and Hessian passes, and the [section on
standard
errors](https://marcosjnez.github.io/latent/articles/pipeline.html#standard-errors)
works through covariance propagation.

### Constraints and outputs

`dconstraints` gathers derivatives contributed by the nodes implementing
constraints, such as
[softmax](https://marcosjnez.github.io/latent/articles/transformations/softmax.html#dconstraints)
and [linear
predictors](https://marcosjnez.github.io/latent/articles/transformations/column_space.html#dconstraints).
`outcomes` collects component outputs, often a local Jacobian.
