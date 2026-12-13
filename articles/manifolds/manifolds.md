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
| [Orthonormal columns](https://marcosjnez.github.io/latent/articles/manifolds/orth.md) | A matrix satisfying \\X^\top X=I\\. |
| [Orthogonal columns](https://marcosjnez.github.io/latent/articles/manifolds/orthog.md) | Perpendicular columns with freely varying nonzero lengths. |
| [Oblique](https://marcosjnez.github.io/latent/articles/manifolds/oblq.md) | Unit-length columns with freely varying angles. |
| [Partially oblique](https://marcosjnez.github.io/latent/articles/manifolds/poblq.md) | Selected diagonal or off-diagonal entries of the Gram matrix are fixed. |
| [Partially oblique blocks](https://marcosjnez.github.io/latent/articles/manifolds/poblq_blocks.md) | Unit-length columns can correlate within specified blocks. Different blocks span mutually perpendicular subspaces. |

### param

The registry in `src/manifolds/manifolds.h` selects a geometry for each
block of parameters. Let \\S_i\\ select the coordinates of block \\i\\
from the full parameter vector \\\theta\\. Each block prepares the
quantities its other methods use.

\\ \begin{aligned} \theta_i &= S_i\theta, & u_i &= S_i u, \\ \theta_i
&\in \mathcal M_i, & u_i &\in T\_{\theta_i}\mathcal M_i. \end{aligned}
\\

The product manifold allows any direction \\u\\ whose blocks are tangent
to their respective manifolds.

### proj

Let \\g=\nabla f(\theta)\\ be the ordinary gradient of the loss. The
manifold gradient \\r_i\\ represents the same differential in the metric
of block \\i\\. For every tangent direction \\u_i\\,

\\ \langle r_i,u_i\rangle\_{\theta_i}=(S_i g)^\top u_i. \\

The product clears the gradient vector and writes each result into the
corresponding coordinates. On a sphere this amounts to removing the
radial part of the gradient. On the simplex the metric also changes its
scale.

### hess

The loss can couple the blocks. For instance, a fitted covariance can
depend on both a free loading and a constrained rotation matrix. The
[fitting
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md)
first differentiates the ordinary gradient along the **full** direction
\\u\\.

\\ \begin{aligned} \dot g &= Dg(\theta)\[u\], \\ g_i &= S_i g, \qquad
\dot g_i = S_i\dot g. \end{aligned} \\

The product clears the Hessian result. Each block uses \\g_i\\, \\\dot
g_i\\ and \\u_i\\ to apply its geometric correction. On the [unit
sphere](https://marcosjnez.github.io/latent/articles/manifolds/unit.html#hess),
for example, the result depends on the normal component of \\g_i\\ even
when \\\dot g_i\\ is fixed.

### retr

Each block maps its trial point back to the constraint set. For
retractions \\R^{(i)}\\, the updated coordinates satisfy

\\ S_i\theta\_{\mathrm{new}}=R^{(i)}\_{\theta_i}(u_i). \\

The product also writes the updated free coordinates to their positions
in the transformation workspace.

### tangent_basis

Let \\B_i\\ contain a local basis for the tangent space of block \\i\\.
Embedding its columns in the full coordinate layout puts zeros outside
the block. The product concatenates the resulting matrices.

\\ T=\begin{bmatrix} S_1^\top B_1 & \cdots & S_m^\top B_m \end{bmatrix}.
\\

When the product has no configured blocks, the routine returns the
identity. For a unit vector \\x\\, the helper `tangent_complement`
constructs a Householder reflection taking a coordinate vector to
\\x/\lVert x\rVert_2\\. Removing that coordinate’s column leaves an
orthonormal basis for \\x^\perp\\.

### dconstraints

Each explicit equality \\c_j(\theta_i)=0\\ contributes first and second
derivatives. In block coordinates these act on directions \\u_i,v_i\\ as

\\ \begin{aligned} Dc_j\[u_i\] &= \nabla c_j^\top u_i, \\ D^2
c_j\[u_i,v_i\] &= u_i^\top \nabla^2 c_j\\v_i. \end{aligned} \\

The implementation stores the derivatives at the corresponding
transformed-parameter indices. See [Constrained
covariance](https://marcosjnez.github.io/latent/articles/pipeline.html#constraints-change-the-inverse).

### outcomes

The product collects the named results by block. Each of the geometries
above returns its embedded basis as `tangent_basis`.

\\ T_i=S_i^\top B_i. \\
