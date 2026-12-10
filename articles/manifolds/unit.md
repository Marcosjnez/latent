# 

# A vector on the unit sphere

A vector $`x\in\mathbb R^m`$ on the unit sphere satisfies
$`x^\mathsf T x=1`$. Suppose $`x`$ is moving with velocity $`u`$.
Differentiating the constraint gives $`x^\mathsf T u=0`$. Thus the
allowed instantaneous changes are perpendicular to $`x`$.

### Projection and Hessian

`choose_unit` selects the entries of the block and `param` reads them
into $`x`$. For an ambient gradient $`g`$, `proj` removes the component
parallel to $`x`$. Define $`P_x(v)=v-x(x^\mathsf T v)`$. The Riemannian
gradient and the Hessian applied to a tangent direction $`u`$ are

``` math
\operatorname{grad} f=P_x(g),\qquad
\operatorname{Hess} f[u]=P_x\!\left(\dot g-(x^\mathsf T g)u\right),
\qquad \dot g=Dg(x)[u].
```

`hess` includes the term involving $`x^\mathsf T g`$ because the tangent
plane changes as $`x`$ moves. Even a linear ambient loss can have
curvature on the sphere.

### Retraction and constraint derivatives

For a nonzero trial vector $`y=x+u`$, `retr` returns
$`R_x(u)=y/\lVert y\rVert_2`$. With $`c(x)=x^\mathsf T x-1`$,
`dconstraints` records

``` math
Dc(x)[u]=2x^\mathsf T u,\qquad D^2c(x)[u,v]=2u^\mathsf T v .
```

The sparse entries are therefore $`2x`$ for the gradient and $`2I_m`$
for the Hessian, placed at the block’s transformed-parameter indices.

`tangent_basis` uses a Householder reflection taking a coordinate axis
to $`x/\lVert x\rVert_2`$. The images of the other $`m-1`$ axes form an
orthonormal basis for $`x^\perp`$. `outcomes` returns those columns
embedded in the full parameter vector as `tangent_basis`.

Source file `src/manifolds/unit.h`.
