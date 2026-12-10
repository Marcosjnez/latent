# 

# Armijo backtracking

A search direction tells us which way to move. The Armijo rule decides
how far to go by asking how much of the decrease predicted by the
current gradient actually occurs. Set `step = "armijo"` in the optimizer
control to select it.

### Sufficient decrease

Let $`F`$ be the loss, $`\theta`$ the current parameters, $`r`$ the
manifold gradient and $`d`$ the proposed direction. The implementation
uses the coordinate dot product $`s_0=d^\top r`$. A descent direction
has $`s_0<0`$. A trial of length $`\alpha`$ evaluates the feasible point
$`R_\theta(\alpha d)`$, where $`R`$ denotes the manifold retraction. In
Euclidean coordinates this point is simply $`\theta+\alpha d`$.

The search accepts the first finite parameter vector and finite loss
satisfying

``` math
F\bigl(R_\theta(\alpha d)\bigr)-F(\theta)\ \leq\ c_1\alpha s_0 .
```

Here $`-\alpha s_0`$ is the predicted decrease from the linear
approximation, and `c1` is the fraction required for acceptance. Each
trial recomputes the transformed parameters and the loss. The gradient
at the current point suffices for the entire search.

### How trial lengths are chosen

The first length is the larger of `ss_min` and the previous length times
`ss_fac`. On the first call, `ss` supplies the previous length. If the
largest absolute coordinate of $`d`$ exceeds one, the initial length is
capped at $`1/\lVert d\rVert_\infty`$. This bounds the largest proposed
coordinate change on that first trial when the cap applies.

After a failed trial, the length is multiplied by `c2` and the search
starts again from the original point. With `c2 = 0.5` each trial is half
as long as the preceding one. The initial floor `ss_min` applies only
when choosing the first trial, so backtracking can select a shorter
step. If all `step_maxit` trials fail, the routine restores the original
point, recomputes its model quantities and records a step length and
loss change of zero.

### A backtrack in one dimension

Take $`F(\theta)=2(\theta-0.5)^2`$, start at $`\theta=0`$ and use
$`d=1`$. The loss is $`0.5`$ and $`s_0=-2`$. With an initial length of
one and `c1 = c2 = 0.5`, the trial at $`\theta=1`$ also has loss $`0.5`$
and fails. At length $`0.5`$ the loss falls to zero. The change is
$`-0.5`$, exactly the required $`c_1\alpha s_0`$, so the second trial is
accepted.

See [Wolfe line
search](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
for the additional slope test and the [optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)
for the algorithms using line searches.

Source file `src/optimization/step_update/armijo.h`.
