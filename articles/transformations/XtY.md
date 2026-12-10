# 

# Product with a transposed left factor

Here $`X`$ is $`p\times q`$ and $`Y`$ is $`p\times r`$. `transform`
computes $`Z=X^\top Y`$. A dot denotes the direction in which each input
moves. The product rule gives the `dtransform` result
``` math
\dot Z=\dot X^\top Y+X^\top\dot Y.
```

### Sending the gradient back

Let $`G`$ be the incoming matrix of derivatives with respect to $`Z`$.
Under the Frobenius inner product, `update_grad` adds the following
contributions to $`X`$ and $`Y`$.
``` math
B_X=YG^\top,\qquad B_Y=XG.
```

Both the factors and the incoming gradient can change along a direction.
`update_dgrad` adds
``` math
\begin{aligned}
\dot B_X&=\dot YG^\top+Y\dot G^\top,\\
\dot B_Y&=\dot XG+X\dot G.
\end{aligned}
```

### Jacobian

Matrices are stacked by columns. `jacobian` forms the matrix $`J`$
specified by
``` math
J\begin{bmatrix}\operatorname{vec}(\dot X)\\ \operatorname{vec}(\dot Y)\end{bmatrix}
=\operatorname{vec}(\dot Z),
```
with $`\dot Z`$ given above. `outcomes` exposes this matrix. The header
builds the two blocks by using a single unit entry in $`X`$ or in $`Y`$
as each successive direction.

Implementation in `src/transformations/XtY.h`.
