# 

# Wolfe line search

The Wolfe search looks for a step that lowers the loss sufficiently and
moves far enough along the proposed direction for the slope to become
less negative. This second property is particularly useful for
[L-BFGS](https://marcosjnez.github.io/latent/articles/optimization/algorithm/lbfgs.md),
which updates its curvature information from successive parameters and
gradients. Select it with `step = "wolfe"`.

### The two tests

Let $`\theta`$ be the current point, $`d`$ a descent direction and
$`r_0`$ the current manifold gradient. At length $`\alpha`$, evaluate
$`\theta_\alpha=R_\theta(\alpha d)`$ using the retraction, then write
$`r_\alpha`$ for the manifold gradient there. The code uses
$`s_0=d^\top r_0`$ and $`s_\alpha=d^\top r_\alpha`$. Both dot products
use the original direction in the stored coordinates. In Euclidean space
$`s_\alpha`$ is the derivative of $`F(\theta+\alpha d)`$ with respect to
$`\alpha`$.

The ordinary acceptance tests are

``` math
F(\theta_\alpha)-F(\theta)\ \leq\ c_1\alpha s_0,
\qquad
s_\alpha\ \geq\ c_2 s_0 .
```

The first inequality is the [Armijo decrease
condition](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md).
The second is the **weak Wolfe curvature condition**. For example, if
$`s_0=-3`$ and `c2 = 0.5`, a trial slope of $`-2`$ is still too
negative. A slope of $`-1`$ meets the curvature condition. In this
routine `c2` controls the slope threshold.

### Bracketing the step

Each search starts at $`\alpha=1/\max(1,\lVert d\rVert_\infty)`$. Its
lower bound starts at zero and the upper bound is initially open.

1.  If the loss is nonfinite, or fails the decrease test beyond the
    roundoff tolerance below, set the upper bound to the trial length.
2.  Otherwise compute the trial gradient. A nonfinite slope gives an
    upper bound. If the slope is still too negative, set the lower bound
    to the trial length.
3.  When both tests pass, keep this trial. To try another length with a
    finite upper bound, bisect the interval. With an open upper bound,
    multiply the length by `ss_fac`.

Near a stationary point, the predicted decrease can be comparable to the
rounding error in the loss. Let
$`\delta=8\epsilon_{\mathrm{mach}}\max(1,|F(\theta)|)`$. If
$`|c_1\alpha s_0|\leq\delta`$ and the loss change is at most $`\delta`$,
the search evaluates the slope even if strict sufficient decrease
failed. In this case it accepts a curvature-satisfying trial only if the
gradient norm also falls. Otherwise the trial sets the upper bound.

The search stops after `step_maxit` trials or when the next length falls
below `step_eps`. Its fallback is the lowest-loss trial saved while the
sufficient-decrease test held, the objective strictly improved and the
finite slope was still too negative. If no such trial was saved, it
selects length zero. The loss is recomputed at the selected point.

### A search that lengthens the step

For $`F(\theta)=(\theta-3)^2/2`$, start at $`\theta=0`$ with $`d=1`$,
`c1 = 0.1`, `c2 = 0.5` and `ss_fac = 2`. At $`\alpha=1`$ the loss drops
from $`4.5`$ to $`2`$, but the slope is $`-2`$. The upper bound is open,
so the search tries $`\alpha=2`$. The loss is now $`0.5`$ and the slope
is $`-1`$. Both tests pass.

[Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)

Source file `src/optimization/step_update/wolfe.h`.
