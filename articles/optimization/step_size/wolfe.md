# 

# Wolfe line search

The Wolfe search looks for a step that lowers the loss sufficiently and
moves far enough along the proposed direction for the slope to become
less negative. This second property is particularly useful for
[L-BFGS](https://marcosjnez.github.io/latent/articles/optimization/algorithm/lbfgs.md),
which updates its curvature information from successive parameters and
gradients. Select it with `step = "wolfe"`.

### Trial point

Let \\\theta\\ be the current point, \\d\\ a descent direction and
\\r_0\\ the current manifold gradient. At length \\\alpha\\, evaluate
the retraction and write \\r\_\alpha\\ for the manifold gradient at the
trial point.

\\ \begin{aligned} \theta\_\alpha&=R\_\theta(\alpha d), \\ s_0&=d^\top
r_0,\qquad s\_\alpha=d^\top r\_\alpha. \end{aligned} \\

Both dot products use the original direction in the stored coordinates.
In Euclidean space \\s\_\alpha\\ is the derivative of \\F(\theta+\alpha
d)\\ with respect to \\\alpha\\.

### Sufficient decrease

The first test is the [Armijo decrease
condition](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md).

\\ F(\theta\_\alpha)-F(\theta)\le c_1\alpha s_0. \\

### Curvature

The second test is the **weak Wolfe curvature condition**. In this
routine `c2` controls the slope threshold.

\\ s\_\alpha\ge c_2 s_0. \\

For example, if \\s_0=-3\\ and `c2 = 0.5`, a trial slope of \\-2\\ is
still too negative. A slope of \\-1\\ meets the curvature condition.

### Bracketing the step

The lower bound \\L\\ starts at zero and the upper bound \\U\\ is
initially open. The first length is

\\ \alpha_0=\frac{1}{\max(1,\lVert d\rVert\_\infty)}. \\

1.  If the loss is nonfinite, or fails the decrease test beyond the
    roundoff tolerance below, set the upper bound to the trial length.
2.  Otherwise compute the trial gradient. A nonfinite slope gives an
    upper bound. If the slope is still too negative, set the lower bound
    to the trial length.
3.  When both tests pass, keep this trial. To try another length with a
    finite upper bound, bisect the interval. With an open upper bound,
    multiply the length by \\\gamma\\, set by `ss_fac`.

\\ \alpha\_{\mathrm{next}}= \begin{cases} (L+U)/2,& U\<\infty, \\
\gamma\alpha,& U=\infty. \end{cases} \\

### Roundoff

Near a stationary point, the predicted decrease can be comparable to the
rounding error in the loss. The search evaluates the slope even if
sufficient decrease failed, provided that

\\ \begin{aligned} \delta&=8\epsilon\_{\mathrm{mach}}\max(1,\lvert
F(\theta)\rvert), \\ \lvert c_1\alpha s_0\rvert&\le\delta, \\
F(\theta\_\alpha)-F(\theta)&\le\delta. \end{aligned} \\

In this case a trial satisfying the curvature test is accepted only if
\\\lVert r\_\alpha\rVert_2\<\lVert r_0\rVert_2\\. Otherwise that trial
sets the upper bound.

### update

The search stops after `step_maxit` trials or when the next length falls
below `step_eps`. Its fallback is the lowest-loss trial saved while the
sufficient-decrease test held, the objective strictly improved and the
finite slope was still too negative. If no such trial was saved, it
selects length zero. For the selected length \\\alpha\_\*\\,

\\ \theta\_{\mathrm{new}}= \begin{cases}
R\_\theta(\alpha\_\*d),&\alpha\_\*\>0, \\ \theta,&\alpha\_\*=0.
\end{cases} \\

The loss is recomputed at the selected point after a fallback.

### A search that lengthens the step

For \\F(\theta)=(\theta-3)^2/2\\, start at \\\theta=0\\ with \\d=1\\,
`c1 = 0.1`, `c2 = 0.5` and `ss_fac = 2`. At \\\alpha=1\\ the loss drops
from \\4.5\\ to \\2\\, but the slope is \\-2\\. The upper bound is open,
so the search tries \\\alpha=2\\. The loss is now \\0.5\\ and the slope
is \\-1\\. Both tests pass.

[Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)

Source file `src/optimization/step_update/wolfe.h`.
