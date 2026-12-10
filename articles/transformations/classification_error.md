# 

# Classification-error probabilities

Each row of $`P`$ contains the posterior class probabilities of a case
or response pattern. With proportional assignment set $`A=P`$. With
modal assignment put a one in the most probable class of each row of
$`A`$ and zeros elsewhere. Let $`w`$ be the case frequencies,
$`W=\operatorname{Diag}(w)`$, $`s=P^\top w`$, and
$`S=\operatorname{Diag}(s)`$. Each class needs positive mass.

### Value and direction

`transform` computes $`D=S^{-1}P^\top W A`$. Row $`k`$ gives the
probabilities of assignment to the different classes conditional on true
class $`k`$. For example, $`D_{12}`$ is the probability of assigning
class 2 to a member of class 1.

Let $`h=1`$ for proportional and $`h=0`$ for modal assignment. Locally
$`\dot A=h\dot P`$. Modal derivatives hold the winning class fixed and
are piecewise defined at ties. Set
$`\dot S=\operatorname{Diag}(\dot P^\top w)`$. `dtransform` gives
``` math
\dot D=S^{-1}(\dot P^\top WA+P^\top W\dot A-\dot S D).
```

The helper `evaluate` performs the value calculation and keeps the
assignments, class masses and weighted posteriors. `directional` uses
these same quantities for the displayed direction.

### Sending the gradient back

For the incoming gradient $`G`$ at $`D`$, set $`T=S^{-1}G`$ and
$`u=(T\odot D)\mathbf1`$. `update_grad` adds
``` math
B=W(A T^\top+hPT-\mathbf1u^\top).
```
Here `input_gradient` computes the expression inside parentheses. The
outer multiplication by $`W`$ applies the case frequencies. Write
$`\dot T=S^{-1}(\dot G-\dot S T)`$ and
$`\dot u=(\dot T\odot D+T\odot\dot D)\mathbf1`$. `update_dgrad` adds
``` math
\dot B=W(\dot A T^\top+A\dot T^\top+h\dot P T+hP\dot T-\mathbf1\dot u^\top).
```

### Jacobian and the effect of frequencies

For case $`i`$ and posterior class $`j`$, the explicit entries of
`jacobian` are
``` math
\frac{\partial D_{kc}}{\partial P_{ij}}
=\frac{w_i}{s_k}
\left[\mathbf1_{j=k}(A_{ic}-D_{kc})+
h\,\mathbf1_{j=c}P_{ik}\right].
```
The separate `frequency_derivatives` function holds the posteriors fixed
and gives $`\partial D_{kc}/\partial w_i=P_{ik}(A_{ic}-D_{kc})/s_k`$.
This captures a different source of variation when response-pattern
counts are sampled. `outcomes` exposes $`D`$ as `classification_error`.

Implementation in `src/transformations/classification_error.h`.
