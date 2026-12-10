# 

# Congruence with a transposed left factor

Here $`X`$ is $`p\times q`$ and $`Y`$ is $`p\times p`$. `transform`
computes $`Z=X^\top YX`$. A dot denotes the direction in which each
input moves. The product rule gives the `dtransform` result
``` math
\dot Z=\dot X^\top YX+X^\top\dot Y X+X^\top Y\dot X.
```

### Sending the gradient back

Let $`G`$ be the incoming matrix of derivatives with respect to $`Z`$.
Under the Frobenius inner product, `update_grad` adds the following
contributions to $`X`$ and $`Y`$.
``` math
B_X=YXG^\top+Y^\top XG,\qquad B_Y=XGX^\top.
```

Both the factors and the incoming gradient can change along a direction.
`update_dgrad` adds
``` math
\begin{aligned}
\dot B_X&=(\dot YX+Y\dot X)G^\top+YX\dot G^\top+(\dot Y^\top X+Y^\top\dot X)G+Y^\top X\dot G,\\
\dot B_Y&=\dot XGX^\top+X\dot GX^\top+XG\dot X^\top.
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

Implementation in `src/transformations/XtYX.h`.
