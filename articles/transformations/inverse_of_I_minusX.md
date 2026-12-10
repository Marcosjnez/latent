# 

# Inverse of identity minus a matrix

`transform` computes $`Z=(I-X)^{-1}`$. Differentiating $`(I-X)Z=I`$
gives $`(I-X)\dot Z=\dot X Z`$. In a path model this inverse propagates
changes through the structural paths. The implementation checks that the
input and the inverse are finite.

### Direction and gradient

For an input direction $`\dot X`$, `dtransform` computes
$`\dot Z=Z\dot X Z`$. For an incoming matrix gradient $`G`$,
`update_grad` adds $`B=Z^\top GZ^\top`$. `update_dgrad` adds
``` math
\dot B=\big(\dot Z^\top GZ^\top+Z^\top\dot G Z^\top+Z^\top G\dot Z^\top\big).
```
Here $`\dot G`$ is the directional change in the gradient arriving from
subsequent operations.

In column-major coordinates `jacobian` returns $`(Z^\top\otimes Z)`$,
which `outcomes` exposes as `jacobian`.

Implementation in `src/transformations/inverse_of_I_minusX.h`.
