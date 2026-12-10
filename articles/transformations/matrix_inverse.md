# 

# Inverse of a matrix

`transform` computes $`Z=X^{-1}`$. Differentiating $`XZ=I`$ gives
$`\dot X Z+X\dot Z=0`$. The input $`X`$ must be square and invertible.

### Direction and gradient

For an input direction $`\dot X`$, `dtransform` computes
$`\dot Z=-Z\dot X Z`$. For an incoming matrix gradient $`G`$,
`update_grad` adds $`B=-Z^\top GZ^\top`$. `update_dgrad` adds
``` math
\dot B=-\big(\dot Z^\top GZ^\top+Z^\top\dot G Z^\top+Z^\top G\dot Z^\top\big).
```
Here $`\dot G`$ is the directional change in the gradient arriving from
subsequent operations.

In column-major coordinates `jacobian` returns $`-(Z^\top\otimes Z)`$,
which `outcomes` exposes as `jacobian`.

Implementation in `src/transformations/matrix_inverse.h`.
