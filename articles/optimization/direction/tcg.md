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

### Quadratic model

Let \\g\\ be the manifold gradient at the current parameters, \\s\\ a
proposed displacement in the tangent space, and \\H\[s\]\\ the manifold
Hessian applied to \\s\\. The quadratic model for the change in loss is

\\ q(s)=g^\top s+\tfrac12 s^\top H\[s\]. \\

The Newton equation is \\H\[s\]=-g\\. When the curvature is positive
definite in Euclidean coordinates, its solution minimizes this
quadratic. The trust-region variant also requires \\\lVert
s\rVert_2\le\Delta\\, where \\\Delta\\ is the current radius. The
implementation uses ordinary dot products and norms of the stored
tangent vectors, including for blocks with a probability-dependent
manifold metric.

### Initial direction

The residual \\r=-g-H\[s\]\\ measures how far the current move is from
solving the Newton equation. The first search direction \\p\\ equals the
initial residual.

\\ s=0,\qquad r=-g,\qquad p=r. \\

If \\g=0\\, the routine returns the zero move.

### Directional curvature

The Hessian action \\w\\ in direction \\p\\ gives the curvature
\\\kappa\\.

\\ w=H\[p\],\qquad \kappa=p^\top w. \\

The transformations propagate \\p\\ forward with `dtransform`, the
estimators differentiate their gradients with `dG`, and the
transformations propagate those derivatives back with `update_dgrad`.
The manifold reads the current parameter blocks and applies its `hess`
method. Each iteration therefore needs the action in one direction. See
the [model derivative
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.html#differentiating-the-gradient-in-one-direction).

### Interior update

For positive curvature, take a trial step along \\p\\. If the trial is
inside the allowed radius, or no radius applies, update the displacement
and residual.

\\ \begin{aligned} \alpha&=\frac{r^\top r}{\kappa}, \\
s\_{\mathrm{new}}&=s+\alpha p, \\ r\_{\mathrm{new}}&=r-\alpha w.
\end{aligned} \\

An interior step with sufficiently small residual ends the solve.
Otherwise, compute the next conjugate direction and continue from the
new displacement and residual.

\\ p\_{\mathrm{new}}=r\_{\mathrm{new}}+ \frac{r\_{\mathrm{new}}^\top
r\_{\mathrm{new}}}{r^\top r}\\p. \\

### Boundary update

When a bounded trial reaches or crosses the radius, start from the last
interior \\s\\ and return \\s+\tau p\\ with \\\lVert s+\tau
p\rVert_2=\Delta\\. Expanding the norm gives the positive root

\\ \begin{aligned} a&=p^\top p,\qquad b=s^\top p, \\ c&=s^\top
s-\Delta^2, \\ \tau&=\frac{-b+\sqrt{b^2-ac}}{a}. \end{aligned} \\

Zero or negative curvature also triggers this boundary move in a bounded
run. The routine marks the boundary as reached, which lets the
trust-region controller enlarge the radius if the actual reduction
agrees well with the predicted reduction.

### Unbounded direction

If the curvature is zero or negative in an unbounded run, TCG returns

\\ s\_{\mathrm{returned}}= \begin{cases} -g, & \text{first iteration},
\\ s, & \text{later iterations}. \end{cases} \\

Nonfinite curvature ends either run immediately, retaining the current
displacement except for the first unbounded iteration, which falls back
to \\-g\\. The outer Newton algorithm checks that its line-search
direction is finite and has negative slope.

### Stopping rule

Both variants stop after an interior update if

\\ \lVert r\_{\mathrm{new}}\rVert_2 \<\lVert g\rVert_2\min(\lVert
g\rVert_2,0.01). \\

For example, when \\\\g\\=0.1\\, the residual threshold is \\0.001\\.
When \\\\g\\=0.001\\, the threshold tightens to \\0.000001\\. The
control `tcg_maxit` limits the inner iterations for one proposal. The
outer Newton convergence test is a separate check on the gradient of the
fitted loss.

### A two-coordinate example

Take \\g=(-2,0)^\top\\ and \\H=\operatorname{diag}(2,1)\\. The first
search direction is \\p=(2,0)^\top\\, with \\p^\top H\[p\]=8\\. The
unbounded update uses \\\alpha=4/8\\ and returns \\s=(1,0)^\top\\, which
solves the Newton equation exactly. With radius \\\Delta=0.5\\, the same
trial crosses the boundary. The positive root gives \\\tau=0.25\\ and
the returned move is \\(0.5,0)^\top\\. Its predicted loss reduction is
\\-q(s)=0.75\\. The trust-region controller evaluates the actual loss to
decide whether to accept it.

The two overloads are implemented in `src/optimization/direction/tcg.h`.
[Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
