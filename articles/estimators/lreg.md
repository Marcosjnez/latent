# 

# Linear least squares

`src/estimators/lreg/lreg.h`

Given a fixed design matrix $`X`$, response vector $`y`$, and
coefficient vector $`\beta`$, `param` reads the coefficients and
calculates $`r=y-X\beta`$. `F` adds the residual sum of squares

``` math
F=r^\top r .
```

There is no factor of $`1/2`$ or division by the number of cases. This
convention explains the factor of two in its derivatives.

### Gradient and directional gradient

A coefficient direction $`v`$ changes the residual by $`-Xv`$. The `G`
and `dG` methods therefore implement

``` math
g_\beta=-2X^\top r,\qquad
\dot g_\beta=2X^\top(Xv).
```

The second expression gives the effect of the Hessian on $`v`$ through
matrix–vector products. Near a solution, the columns of $`X`$ are
orthogonal to the residual vector. `outcomes` reports the fitted
residual sum of squares.
