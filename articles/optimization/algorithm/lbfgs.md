# 

# Limited-memory BFGS

`src/optimization/algorithm/lbfgs.h`

L-BFGS learns how the gradient changes when the parameters move. It
stores a short history of these changes and uses them to scale the next
search direction. This is the default optimizer for
[`lcfa()`](https://marcosjnez.github.io/latent/articles/optimization/reference/lcfa.md)
and
[`lca()`](https://marcosjnez.github.io/latent/articles/optimization/reference/lca.md).
It can also be requested for an
[EM](https://marcosjnez.github.io/latent/articles/optimization/algorithm/EM.md)
M step with `mopt = "lbfgs"`.

### Learning curvature from a step

Let $`\theta`$ be the vector of free coordinates and $`r`$ the manifold
gradient. The first direction is $`-r`$. After an accepted step, form

``` math
s=\theta_{\mathrm{new}}-\theta_{\mathrm{old}},\qquad
y=r_{\mathrm{new}}-r_{\mathrm{old}}.
```

A positive value of $`s^\top y`$ indicates that moving along $`s`$
increased the gradient along that direction. In one dimension, for
$`F(\theta)=a\theta^2/2`$ with $`a>0`$, we have $`y=as`$, so a single
nonzero pair recovers the inverse curvature $`s/y=1/a`$.

The implementation computes both differences directly in the stored
coordinates, including when a retraction was used. A pair is usable only
if the relevant quantities are finite, $`y^\top y>0`$, and $`s^\top y`$
exceeds $`\sqrt{\epsilon_{\mathrm{machine}}}\,\|s\|_2\|y\|_2`$. The
algorithm keeps recent pairs in a buffer whose capacity is the smaller
of `M` and `maxit`. When the newest pair fails the check, it uses
$`-r_{\mathrm{new}}`$ for the next step and retains the older pairs for
later use.

### Constructing the next direction

Start with $`v=r_{\mathrm{new}}`$. For each retained pair, write
$`\rho_i=1/(s_i^\top y_i)`$. The following three operations apply the
inverse-curvature approximation to $`v`$.

1.  Visit pairs from newest to oldest. Save $`a_i=\rho_i s_i^\top v`$
    and replace $`v`$ by $`v-a_i y_i`$.
2.  Scale $`v`$ by $`(s^\top y)/(y^\top y)`$ using the newest pair.
3.  Visit the pairs from oldest to newest. Compute
    $`b_i=\rho_i y_i^\top v`$ and replace $`v`$ by $`v+(a_i-b_i)s_i`$.

The candidate direction is $`-v`$. If $`v`$ is nonfinite or
$`v^\top r_{\mathrm{new}}\leq 0`$, the routine clears the history and
uses $`-r_{\mathrm{new}}`$. With $`p`$ free coordinates and $`m`$
retained pairs, both the storage and the work of the recursion scale as
$`O(mp)`$.

### Step and convergence

An
[Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
or
[Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
search evaluates retracted trial points. At each loop entry the method
declares convergence when $`r`$ is empty or
$`\|r\|_2/\sqrt p\leq\varepsilon`$, where `eps` sets $`\varepsilon`$. A
zero step ends the run. The maximum number of updates is `maxit`.
Setting `M = 0` uses steepest-descent directions throughout, with the
L-BFGS stopping rule. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
