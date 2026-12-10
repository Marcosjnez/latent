# 

# Matrix times a vector

Given $`X`$ of size $`p\times q`$ and a vector $`v`$ of length $`q`$,
`transform` forms $`y=Xv`$. `dtransform` propagates changes in either
input,
``` math
\dot y=\dot Xv+X\dot v.
```
For an incoming vector gradient $`g`$, `update_grad` adds
$`B_X=gv^\top`$ and $`b_v=X^\top g`$ to the corresponding input
gradients. `update_dgrad` adds
``` math
\dot B_X=\dot g v^\top+g\dot v^\top,\qquad
\dot b_v=\dot X^\top g+X^\top\dot g.
```

With column-major coordinates for $`X`$, `jacobian` returns
$`[\,v^\top\otimes I_p\quad X\,]`$. The same matrix is available through
`outcomes`.

Implementation in `src/transformations/matrix_vector.h`.
