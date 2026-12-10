# 

# Squaring a vector

`transform` squares the input entry by entry, $`y=x\odot x`$. This gives
nonnegative output, with equal output for $`x_i`$ and $`-x_i`$. The two
inputs have opposite slopes.

For an input direction $`\dot x`$, `dtransform` gives
$`\dot y=2x\odot\dot x`$. The local `jacobian` is
$`J=2\operatorname{Diag}(x)`$.

For an incoming gradient $`g`$, `update_grad` adds $`2x\odot g`$ to the
input gradient. `update_dgrad` adds
``` math
2x\odot\dot g+2\dot x\odot g.
```
Here $`\dot g`$ is the directional change of the incoming gradient. At
$`x_i=0`$ the first derivative vanishes, but the curvature term
$`2\dot x_i g_i`$ can still contribute. `outcomes` exposes the Jacobian.

Implementation in `src/transformations/square_vector.h`.
