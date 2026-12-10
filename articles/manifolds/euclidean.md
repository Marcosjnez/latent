# 

# Euclidean coordinates

A Euclidean block consists of $`m`$ unrestricted parameters
$`x\in\mathbb R^m`$. For example, a regression coefficient can move in
any real direction. The block selects entries of the optimizer’s
parameter vector and uses the ordinary inner product $`u^\mathsf Tv`$.

### Gradient and curvature

`choose_euclidean` reads the coordinate indices. `param` needs no
auxiliary matrix. If $`g`$ is the gradient of the loss in these
coordinates and $`u`$ is a proposed direction, write $`\dot g=Dg(x)[u]`$
for the change in gradient. Every direction is tangent, so `proj` and
`hess` give

``` math
\operatorname{grad} f(x)=g,\qquad
\operatorname{Hess} f(x)[u]=\dot g .
```

### Steps, constraints and output

The optimizer first forms $`y=x+u`$. The retraction `retr` leaves this
trial point in place, giving $`R_x(u)=x+u`$. There are no constraint
derivatives for `dconstraints` to append.

`tangent_basis` returns the $`m`$ selected columns of the identity
matrix for the **whole** parameter vector. This places zeros on
coordinates belonging to other blocks. `outcomes` returns this matrix as
`tangent_basis`.

Source file `src/manifolds/euclidean.h`.
