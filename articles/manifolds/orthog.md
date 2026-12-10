# 

# Perpendicular columns with free lengths

This manifold represents a $`p\times q`$ matrix $`X`$ with mutually
perpendicular, nonzero columns, where $`p\ge q`$. Their lengths are
parameters. Thus $`X^\mathsf T X`$ is diagonal and its diagonal entries
can vary.

### Projection and Hessian

`choose_orthog` supplies the shape and coordinate indices. `param`
reshapes them into $`X`$ in column order. A tangent direction $`U`$
makes all off-diagonal entries of $`X^\mathsf T U+U^\mathsf T X`$
vanish. To remove the normal component from a matrix $`Z`$,
`normal_coefficients` forms the symmetric matrix $`A(Z)`$ with zero
diagonal and

``` math
A(Z)_{ij}=\frac{(X^\mathsf T Z+Z^\mathsf T X)_{ij}}
{\lVert x_i\rVert^2+\lVert x_j\rVert^2},\qquad i\ne j.
```

`project` computes $`P_X(Z)=Z-XA(Z)`$. For the loss gradient $`G`$ and
its directional change $`\dot G=DG(X)[U]`$, `proj` and `hess` use

``` math
\operatorname{grad}f=P_X(G),\qquad
\operatorname{Hess}f[U]=P_X\bigl(\dot G-U A(G)\bigr).
```

### Retraction and constraint derivatives

For a full-rank trial matrix $`Y=X+U`$, `retract` takes a thin QR
decomposition with positive diagonal in $`R`$. `retr` retains the
**trial** column lengths,

``` math
R_X(U)=Q\operatorname{diag}(\lVert y_1\rVert,\ldots,\lVert y_q\rVert).
```

`dconstraints` uses $`c_{ij}=x_i^\mathsf T x_j`$ for $`i<j`$. Its two
derivatives are the $`(i,j)`$ entries of $`X^\mathsf T U+U^\mathsf T X`$
and $`U^\mathsf T V+V^\mathsf T U`$, respectively.

### Tangent coordinates

Let $`n_j=\lVert x_j\rVert`$ and $`q_j=x_j/n_j`$. `tangent_basis`
includes a length change along $`q_j`$ in each column. For each pair
$`i<j`$ it also includes one direction with $`n_i q_j`$ in column $`i`$
and $`-n_j q_i`$ in column $`j`$, normalized by $`\sqrt{n_i^2+n_j^2}`$.
Any orthogonal complement of the current column space supplies a further
$`p-q`$ directions per column. `outcomes` returns the resulting
$`pq-q(q-1)/2`$ orthonormal columns in the global `tangent_basis`
layout.

Source file `src/manifolds/orthog.h`.
