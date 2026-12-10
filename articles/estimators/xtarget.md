# 

# Target rotation of loadings and factor associations

Extended target rotation can encourage both a loading pattern and a
pattern of factor associations. Let $`\Lambda`$ be $`p\times q`$ and let
$`\Psi`$ be $`q\times q`$. Each block has a target
($`T_\Lambda,T_\Psi`$) and a same-size matrix of weights
($`W_\Lambda,W_\Psi`$). The scalar $`w`$ sets the importance of the
second block.

`param` forms the two residuals
$`E_\Lambda=W_\Lambda\odot(\Lambda-T_\Lambda)`$ and
$`E_\Psi=W_\Psi\odot(\Psi-T_\Psi)`$. Then `F` adds
``` math
f=\tfrac12\|E_\Lambda\|_F^2+\tfrac{w}{2}\|E_\Psi\|_F^2 .
```
`G` adds the following pair of gradient matrices. `dG` uses the
corresponding pair of directions $`(U,V)`$:
``` math
\begin{aligned}
G_\Lambda &=W_\Lambda\odot E_\Lambda, &
G_\Psi &=wW_\Psi\odot E_\Psi,\\
\dot G_\Lambda &=(W_\Lambda\odot W_\Lambda)\odot U, &
\dot G_\Psi &=w(W_\Psi\odot W_\Psi)\odot V .
\end{aligned}
```
The norm sums over the supplied **full** $`\Psi`$ matrix. If both
entries of a symmetric pair have positive weights, both enter this sum.
Shared upstream coordinates receive the contributions from both entries
through the transformation graph.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/xtarget.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
