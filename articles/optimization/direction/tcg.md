# 

# Truncated conjugate gradients

At each [Newton
iteration](https://marcosjnez.github.io/latent/articles/optimization/algorithm/newton.md),
the optimizer has a gradient and can ask how the gradient changes in any
given direction. Truncated conjugate gradients (TCG) uses those two
pieces of information to propose a move. With a [trust
region](https://marcosjnez.github.io/latent/articles/optimization/step_size/trust.md),
it can return a move exactly on the boundary. With a line search, it
returns a direction whose length the line search can adjust.

### What is being solved?

Let $`g`$ be the manifold gradient at the current parameters, $`s`$ a
proposed displacement in the tangent space, and $`H[s]`$ the manifold
Hessian applied to $`s`$. The quadratic model for the change in loss is
``` math
q(s)=g^\top s+\tfrac12 s^\top H[s].
```
The Newton equation is $`H[s]=-g`$. When the curvature is positive
definite in Euclidean coordinates, its solution minimizes this
quadratic. The trust-region variant also requires $`\|s\|\leq\Delta`$,
where $`\Delta`$ is the current radius. The implementation uses ordinary
dot products and norms of the stored tangent vectors, including for
blocks with a probability-dependent manifold metric.

### How one iteration works

Start with $`s=0`$. The residual $`r=-g-H[s]`$ measures how far the
current move is from solving the Newton equation. Initially $`r=-g`$ and
the first search direction is $`p=r`$. If $`g=0`$, the routine returns
the zero move.

1.  Compute $`w=H[p]`$ and the curvature $`p^\top w`$. For positive
    curvature, take a trial step of length
    $`\alpha=(r^\top r)/(p^\top w)`$ along $`p`$.
2.  If the trial is inside the allowed radius, or no radius applies,
    update $`s\leftarrow s+\alpha p`$ and
    $`r_{\mathrm{new}}=r-\alpha w`$. In the bounded run a trial that
    reaches or crosses the radius goes directly to the boundary
    calculation below.
3.  If the residual is sufficiently small, return $`s`$. Otherwise set
    ``` math
    p\leftarrow r_{\mathrm{new}}+
    \frac{r_{\mathrm{new}}^\top r_{\mathrm{new}}}{r^\top r}\,p,
    ```
    replace $`r`$ by $`r_{\mathrm{new}}`$, and continue up to the inner
    iteration limit.

The Hessian action in the first step comes from the fitted model itself.
The transformations propagate $`p`$ forward with `dtransform`, the
estimators differentiate their gradients with `dG`, and the
transformations propagate those derivatives back with `update_dgrad`.
The manifold reads the current parameter blocks and applies its `hess`
method. Each iteration therefore needs the action in one direction.
[Model derivative
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.html#differentiating-the-gradient-in-one-direction).

### Boundary and stopping rules

If a bounded move reaches the boundary, start from the last interior
$`s`$ and return $`s+\tau p`$ with $`\|s+\tau p\|=\Delta`$. Expanding
the norm gives the positive root
``` math
\tau=\frac{-s^\top p+
\sqrt{(s^\top p)^2+(p^\top p)(\Delta^2-s^\top s)}}{p^\top p}.
```
Zero or negative curvature also triggers this boundary move in a bounded
run. The routine marks the boundary as reached, which lets the
trust-region controller enlarge the radius if the actual reduction
agrees well with the predicted reduction.

In an unbounded run, zero or negative curvature on the first iteration
gives the negative gradient. If it occurs later, TCG returns the
displacement already accumulated. Nonfinite curvature ends either run
immediately, retaining the current displacement except for the first
unbounded iteration, which falls back to $`-g`$. The outer Newton
algorithm checks that its line-search direction is finite and has
negative slope.

Both variants stop after an interior update if
``` math
\|r_{\mathrm{new}}\| < \|g\|\,\min(\|g\|,0.01).
```
For example, when $`\|g\|=0.1`$, the residual threshold is $`0.001`$.
When $`\|g\|=0.001`$, the threshold tightens to $`0.000001`$. The
control `tcg_maxit` limits the inner iterations for one proposal. The
outer Newton convergence test is a separate check on the gradient of the
fitted loss.

### A two-coordinate example

Take $`g=(-2,0)^\top`$ and $`H=\operatorname{diag}(2,1)`$. The first
search direction is $`p=(2,0)^\top`$, with $`p^\top H[p]=8`$. The
unbounded update uses $`\alpha=4/8`$ and returns $`s=(1,0)^\top`$, which
solves the Newton equation exactly. With radius $`\Delta=0.5`$, the same
trial crosses the boundary. The positive root gives $`\tau=0.25`$ and
the returned move is $`(0.5,0)^\top`$. Its predicted loss reduction is
$`-q(s)=0.75`$. The trust-region controller evaluates the actual loss to
decide whether to accept it.

The two overloads are implemented in `src/optimization/direction/tcg.h`.
[Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
