# 

# Cross-product of a matrix

For a square $`p\times p`$ input $`X`$, `transform` produces the Gram
matrix $`R=X^\top X`$. Each entry is an inner product of columns of
$`X`$. For a direction $`\dot X`$, `dtransform` returns
``` math
\dot R=\dot X^\top X+X^\top\dot X.
```

Let $`G`$ denote the gradient arriving at $`R`$. `update_grad` adds
$`X(G+G^\top)`$ to the input gradient. The two terms arise because $`X`$
enters both factors. `update_dgrad` adds
``` math
\dot X(G+G^\top)+X(\dot G+\dot G^\top).
```
When output entries share storage, the reverse routines keep the
gradient on the last entry assigned to each shared index, setting
earlier copies to zero.

For a matrix $`E_k`$ with a unit in the $`k`$th column-major input
position, column $`k`$ of `jacobian` is
$`\operatorname{vec}(E_k^\top X+X^\top E_k)`$. `outcomes` exposes the
local Jacobian.

Implementation in `src/transformations/crossprod.h`.
