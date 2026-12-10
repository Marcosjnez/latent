# 

# Product of two matrices

Here $`X`$ is $`p\times q`$ and $`Y`$ is $`q\times q`$. `transform`
computes $`Z=XY`$. A dot denotes the direction in which each input
moves. The product rule gives the `dtransform` result
``` math
\dot Z=\dot X Y+X\dot Y.
```

### Sending the gradient back

Let $`G`$ be the incoming matrix of derivatives with respect to $`Z`$.
Under the Frobenius inner product, `update_grad` adds the following
contributions to $`X`$ and $`Y`$.
``` math
B_X=GY^\top,\qquad B_Y=X^\top G.
```

Both the factors and the incoming gradient can change along a direction.
`update_dgrad` adds
``` math
\begin{aligned}
\dot B_X&=\dot GY^\top+G\dot Y^\top,\\
\dot B_Y&=\dot X^\top G+X^\top\dot G.
\end{aligned}
```

### Jacobian

Matrices are stacked by columns. `jacobian` forms the matrix $`J`$
specified by
``` math
J\begin{bmatrix}\operatorname{vec}(\dot X)\\ \operatorname{vec}(\dot Y)\end{bmatrix}
=\operatorname{vec}(\dot Z),
```
with $`\dot Z`$ given above. `outcomes` exposes this matrix.
Equivalently, $`J=[\,Y^\top\otimes I_p\quad I_q\otimes X\,]`$.

Implementation in `src/transformations/XY.h`.
