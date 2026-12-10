# 

# Solving a structural equation for a vector

Let $`A=I-B`$. The matrix $`B`$ contains structural coefficients and
$`v`$ is a vector of direct inputs. `transform` solves $`Ay=v`$, so
$`y=A^{-1}v`$. The implementation reuses a factorization of $`A`$ for
subsequent solves.

### Direction and gradient

Differentiating the linear system avoids forming an inverse.
`dtransform` solves
``` math
A\dot y=\dot v+\dot B y.
```
For an incoming gradient $`g`$, solve $`A^\top u=g`$. `update_grad` adds
$`u y^\top`$ to the gradient of $`B`$ and $`u`$ to the gradient of
$`v`$. `update_dgrad` first solves
``` math
A^\top\dot u=\dot g+\dot B^\top u.
```
It then adds $`\dot u y^\top+u\dot y^\top`$ for $`B`$ and $`\dot u`$ for
$`v`$.

### Jacobian and shared coordinates

`jacobian` and its `outcomes` entry give
$`[\,y^\top\otimes A^{-1}\quad A^{-1}\,]`$ for column-major inputs
$`(B,v)`$. In the reverse routines an output index repeated $`m`$ times
receives $`1/m`$ of its shared incoming gradient at each occurrence.
Contributions at repeated input indices are added.

### Reusing the factorization

`evaluate` forms a pivoted LU factorization $`PA=LU`$ of the finite,
nonsingular matrix $`A`$. For a right-hand side $`r`$, `solve_A` gives
$`z=A^{-1}r`$ by solving $`Lt=Pr`$ followed by $`Uz=t`$. With the
transpose flag, it solves $`U^\top t=r`$, $`L^\top b=t`$ and returns
$`z=P^\top b`$. Updating the value refreshes these factors. Requesting
the local Jacobian refreshes them and solves with unit vectors to obtain
the columns of $`A^{-1}`$.

Implementation in `src/transformations/invAx.h`.
