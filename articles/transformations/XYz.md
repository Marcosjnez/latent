# 

# Two matrices applied to a vector

For $`X`$ of size $`p\times q`$, $`Y`$ of size $`q\times r`$, and a
vector $`z`$ of length $`r`$, `transform` forms $`y=X(Yz)`$. Introduce
the intermediate vector $`w=Yz`$. Then `dtransform` computes
``` math
\dot w=\dot Yz+Y\dot z,\qquad \dot y=\dot Xw+X\dot w.
```

### Sending the gradient back

Let $`g`$ be the incoming gradient and $`b=X^\top g`$. `update_grad`
adds
``` math
B_X=gw^\top,\qquad B_Y=bz^\top,\qquad b_z=Y^\top b.
```
Write $`\dot b=\dot X^\top g+X^\top\dot g`$. `update_dgrad` adds
``` math
\dot B_X=\dot g w^\top+g\dot w^\top,\quad
\dot B_Y=\dot b z^\top+b\dot z^\top,\quad
\dot b_z=\dot Y^\top b+Y^\top\dot b.
```

### Jacobian

With both matrices stacked by columns and inputs in the order $`X,Y,z`$,
`jacobian` and its `outcomes` entry give
``` math
J=[\,w^\top\otimes I_p\quad z^\top\otimes X\quad XY\,].
```

Implementation in `src/transformations/XYz.h`.
