# 

# Logarithm

The logarithm changes a positive coordinate $`x_i`$ into a real-valued
coordinate. `transform` computes $`y=\log x`$ entry by entry. With
$`x=(1,e,e^2)^\top`$, for example, the output is $`(0,1,2)^\top`$.

### Forward direction and Jacobian

A dot denotes a perturbation at the current value of $`x`$. `dtransform`
computes $`\dot y=\dot x/x`$, with division entry by entry. Since each
output depends only on the matching input, `jacobian` returns
``` math
J=\operatorname{Diag}(1/x).
```

### Sending the gradient back

Suppose the loss already has gradient $`g`$ with respect to the log
coordinates. `update_grad` adds $`J^\top g=g/x`$ to the gradient in the
original coordinates.

As $`x`$ moves, both $`g`$ and the reciprocal $`1/x`$ can change. If
$`\dot g`$ is the directional change arriving from later steps,
`update_dgrad` adds
``` math
\frac{\dot g}{x}-\frac{g\odot\dot x}{x^2}.
```
Every operation in this expression is entry by entry. For a scalar
$`x=2`$ with $`g=3`$, moving in direction $`\dot x=1`$ while $`g`$ stays
fixed changes the input gradient at rate $`-3/4`$.

`outcomes` exposes the Jacobian. The value routine uses Armadillo’s
truncated logarithm. Its derivative routines divide by the original
input, so these smooth formulas apply for $`x_i>0`$.

Implementation in `src/transformations/logarithm.h`.
