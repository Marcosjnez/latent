# 

# Congruence with a transposed right factor

Here $`X`$ is $`p\times q`$ and $`Y`$ is $`q\times q`$. `transform`
computes $`Z=XYX^\top`$. A dot denotes the direction in which each input
moves. The product rule gives the `dtransform` result
``` math
\dot Z=\dot X YX^\top+X\dot YX^\top+XY\dot X^\top.
```

### Sending the gradient back

Let $`G`$ be the incoming matrix of derivatives with respect to $`Z`$.
Under the Frobenius inner product, `update_grad` adds the following
contributions to $`X`$ and $`Y`$.
``` math
B_X=GXY^\top+G^\top XY,\qquad B_Y=X^\top GX.
```

Both the factors and the incoming gradient can change along a direction.
`update_dgrad` adds
``` math
\begin{aligned}
\dot B_X&=\dot GXY^\top+G(\dot XY^\top+X\dot Y^\top)+\dot G^\top XY+G^\top(\dot XY+X\dot Y),\\
\dot B_Y&=\dot X^\top GX+X^\top\dot GX+X^\top G\dot X.
\end{aligned}
```

### Jacobian

Matrices are stacked by columns. `jacobian` forms the matrix $`J`$
specified by
``` math
J\begin{bmatrix}\operatorname{vec}(\dot X)\\ \operatorname{vec}(\dot Y)\end{bmatrix}
=\operatorname{vec}(\dot Z),
```
with $`\dot Z`$ given above. `outcomes` exposes this matrix. With
symmetric $`Y`$, $`Z`$ is symmetric. When several outputs share a
parameter index, the reverse routines use the last assigned output entry
for that index. The displayed $`G`$ and $`\dot G`$ then have zeros in
the earlier copies. The local Jacobian is formed before this index
mapping.

Implementation in `src/transformations/XYXt.h`.
