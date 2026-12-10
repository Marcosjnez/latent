# 

# Unit-length matrix columns

The oblique manifold contains $`p\times q`$ matrices
$`X=[x_1,\ldots,x_q]`$ with $`x_j^\mathsf T x_j=1`$ for every column.
Two distinct columns can have any inner product allowed by their
lengths. For instance, their inner product can represent a correlation.

### Projection and Hessian

`choose_oblq` specifies the coordinates and shape. `param` reshapes the
selected coordinates into $`X`$ in column order. For a square matrix
$`M`$, let $`D(M)`$ retain its diagonal and set its other entries to
zero. A tangent matrix $`U`$ satisfies $`D(X^\mathsf T U)=0`$.
Projection removes the radial component from each column,

``` math
P_X(Z)=Z-XD(X^\mathsf T Z).
```

For ambient gradient $`G`$ and its directional derivative
$`\dot G=DG(X)[U]`$, `proj` and `hess` compute

``` math
\operatorname{grad}f=P_X(G),\qquad
\operatorname{Hess}f[U]
=P_X(\dot G)-U D(X^\mathsf T G).
```

These are the sphere formulas applied independently to each column. The
inner product for matrix displacements is
$`\operatorname{tr}(U^\mathsf T V)`$.

### Returning to the manifold

For the trial matrix $`Y=X+U`$, `retr` divides each column $`y_j`$ by
$`\lVert y_j\rVert_2`$. The standalone `oblq` routine uses the same
normalization, and `roblq` starts from independent standard normal
entries.

`dconstraints` represents one equality $`c_j=x_j^\mathsf T x_j-1`$ per
column. For matrix directions $`U,V`$ with columns $`u_j,v_j`$,

``` math
Dc_j[U]=2x_j^\mathsf T u_j,\qquad
D^2 c_j[U,V]=2u_j^\mathsf T v_j.
```

`tangent_basis` places a Householder basis for $`x_j^\perp`$ in each
column block. Together the $`q(p-1)`$ columns are orthonormal in
vectorized coordinates. `outcomes` returns this basis in the full
parameter layout as `tangent_basis`.

Source file `src/manifolds/oblq.h`.
