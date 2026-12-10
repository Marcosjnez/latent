# 

# Square root of a vector

`transform` takes the square root, $`y=\sqrt{x}`$, entry by entry. For
example, it converts variances to standard deviations. The value exists
at zero, while a finite ordinary derivative requires $`x_i>0`$.

For an input direction $`\dot x`$, `dtransform` gives
$`\dot y=\dot x/(2y)`$. The local `jacobian` is
$`J=\operatorname{Diag}(1/(2y))`$. Division and powers here act entry by
entry.

For an incoming gradient $`g`$, `update_grad` adds $`g/(2y)`$ to the
input gradient. If $`\dot g`$ is the directional change in that
gradient, `update_dgrad` adds
``` math
\frac{\dot g}{2y}-\frac{g\odot\dot x}{4y^3}.
```
Small positive inputs amplify both the first derivative and the
curvature term. `outcomes` exposes the Jacobian.

Implementation in `src/transformations/sqrt_vector.h`.
