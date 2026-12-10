# 

# Manifolds and feasible directions

A manifold specifies what may vary freely at the current point. A
covariance built from unconstrained Cholesky coordinates, a vector of
class probabilities constrained to sum to one, and a matrix of
orthonormal factor axes have different feasible directions. The
estimator can use the same gradient interface for all three.

### Choose a geometry

| Geometry | What the coordinates represent |
|----|----|
| [Euclidean](https://marcosjnez.github.io/latent/articles/manifolds/euclidean.md) | Unrestricted scalars, vectors or matrix entries. |
| [Unit sphere](https://marcosjnez.github.io/latent/articles/manifolds/unit.md) | One vector of Euclidean length one. |
| [Simplex](https://marcosjnez.github.io/latent/articles/manifolds/simplex.md) | Positive probabilities whose sum is one, with a probability-weighted metric. |
| [Orthonormal columns](https://marcosjnez.github.io/latent/articles/manifolds/orth.md) | A matrix satisfying $`X^\top X=I`$. |
| [Orthogonal columns](https://marcosjnez.github.io/latent/articles/manifolds/orthog.md) | Perpendicular columns with freely varying nonzero lengths. |
| [Oblique](https://marcosjnez.github.io/latent/articles/manifolds/oblq.md) | Unit-length columns with freely varying angles. |
| [Partially oblique](https://marcosjnez.github.io/latent/articles/manifolds/poblq.md) | Selected diagonal or off-diagonal entries of the Gram matrix are fixed. |
| [Partially oblique blocks](https://marcosjnez.github.io/latent/articles/manifolds/poblq_blocks.md) | Unit-length columns can correlate within specified blocks. Different blocks span mutually perpendicular subspaces. |

### The common methods

`param` reads the current block and prepares the quantities its other
methods use. At a feasible point $`\theta`$, `proj` takes the ordinary
loss gradient and returns the tangent vector that represents the same
derivative in the block’s metric. `hess` receives a tangent direction
$`u`$, the ordinary gradient $`g`$ and its change $`Hu`$. It returns the
change in the manifold gradient with the block’s geometric correction.
The formulas for these two operations depend on the metric. On a sphere,
for example, the same $`Hu`$ produces a different tangent Hessian
depending on the normal component of $`g`$.

`retr` maps a trial point back to the constraint set. `tangent_basis`
supplies columns spanning the independent allowable changes.
`dconstraints` supplies first and second derivatives of explicit
equality constraints when applicable. `outcomes` exposes the block’s
diagnostic quantities. The per-geometry pages spell out the operations
and any additional setup or projection routines.

### Product of manifolds

The registry in `src/manifolds/manifolds.h` instantiates one geometry
for each configured block. For blocks $`\theta_1,\ldots,\theta_m`$, a
product direction $`u`$ consists of the corresponding tangent directions
$`u_1,\ldots,u_m`$. At the product level, `param`, `proj`, `hess`,
`retr` and `dconstraints` delegate to the component methods. The product
clears its gradient or Hessian-action buffer before filling the blocks.
Retraction also writes the updated free coordinates to their positions
in the transformation workspace. `outcomes` collects the named results
by block.

Local basis columns are embedded in the full coordinate layout, with
zeros outside the associated block. The product concatenates these
columns. For a unit vector $`x`$, the helper `tangent_complement`
constructs a Householder reflection taking a coordinate vector to
$`x/\|x\|`$. Removing that coordinate’s column leaves an orthonormal
basis for $`x^\perp`$. When the product has no configured blocks its
basis routine returns the identity.

The product geometry constrains directions blockwise. A loss can still
couple the blocks. For instance, the fitted covariance can depend on
both a free loading and a constrained rotation matrix. The
transformation and estimator passes compute that joint dependence before
the manifold acts on each block. [Full fitting
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md) ·
[Constrained
covariance](https://marcosjnez.github.io/latent/articles/vcov.html#constraints-change-the-inverse).
