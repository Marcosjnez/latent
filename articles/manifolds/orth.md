# 

# Orthonormal matrix columns

Let $`X`$ have $`p`$ rows and $`q`$ orthonormal columns, with
$`p\ge q`$. Its Gram matrix satisfies $`X^\mathsf T X=I_q`$. This is the
Stiefel manifold with the ambient Frobenius inner product.
Differentiating the defining equality shows that a tangent matrix $`U`$
satisfies $`X^\mathsf T U+U^\mathsf T X=0`$.

### Projection and Hessian

`choose_orth` supplies the indices and dimensions. `param` reshapes the
selected coordinates into $`X`$ in column order. Writing
$`\operatorname{sym}(B)=(B+B^\mathsf T)/2`$, the orthogonal projection
of any matrix $`Z`$ onto the tangent space is

``` math
P_X(Z)= Z-X\operatorname{sym}(X^\mathsf T Z).
```

For ambient gradient $`G`$ and directional change $`\dot G=DG(X)[U]`$,
`proj` and `hess` compute

``` math
\operatorname{grad}f=P_X(G),\qquad
\operatorname{Hess}f[U]
=P_X\bigl(\dot G-U\operatorname{sym}(X^\mathsf T G)\bigr).
```

The correction inside the projection accounts for the rotation of the
tangent space along $`U`$.

### Feasible steps

For a full-column-rank trial matrix $`Y=X+U`$, `retract` takes a thin QR
factorization $`Y=QR`$, choosing the signs so that the diagonal of $`R`$
is positive. `retr` writes $`Q`$ back into the optimizer. `orth` applies
the same operation to a supplied matrix. `rorth` applies it to a matrix
of independent standard normal entries.

### Constraints and tangent coordinates

`dconstraints` uses one copy of each entry on or below the diagonal of
$`C(X)=X^\mathsf T X-I_q`$. The same entries of the following matrices
give their first and second derivatives,

``` math
DC[U]=X^\mathsf T U+U^\mathsf T X,\qquad
D^2C[U,V]=U^\mathsf T V+V^\mathsf T U.
```

A tangent direction has the form $`X\Omega+X_\perp K`$, where
$`\Omega^\mathsf T=-\Omega`$ and $`X_\perp`$ is an orthonormal basis for
the complement of the column space. `tangent_basis` takes one normalized
skew-symmetric coordinate at a time for $`\Omega`$ and one matrix unit
at a time for $`K`$. This gives $`pq-q(q+1)/2`$ orthonormal columns.
`outcomes` embeds them in the full coordinate vector under
`tangent_basis`.

Source file `src/manifolds/orth.h`.
