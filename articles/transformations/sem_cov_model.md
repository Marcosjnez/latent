# 

# Model-implied covariance in a factor model

Let $`\Lambda`$ be the $`p\times q`$ loading matrix, $`\Phi`$ the latent
covariance and $`\Theta`$ the residual covariance. `transform` computes
``` math
S=\Lambda\Phi\Lambda^\top+\Theta.
```
The first term represents covariance explained by the factors.
Structural regressions can enter upstream through the latent covariance
supplied to this transformation.

### Direction

`dtransform` gives
``` math
\dot S=\dot\Lambda\Phi\Lambda^\top+\Lambda\dot\Phi\Lambda^\top+
\Lambda\Phi\dot\Lambda^\top+\dot\Theta.
```

### Sending the gradient back

For an incoming matrix gradient $`G`$, `update_grad` adds
``` math
B_\Lambda=G\Lambda\Phi^\top+G^\top\Lambda\Phi,\quad
B_\Phi=\Lambda^\top G\Lambda,\quad B_\Theta=G.
```
If multiple output entries share storage, the earlier copies receive
zero in $`G`$ and $`\dot G`$. This matters for symmetric covariance
matrices.

Put $`U=\Lambda\Phi^\top`$, $`V=\Lambda\Phi`$ and use the product rule
for $`\dot U=\dot\Lambda\Phi^\top+\Lambda\dot\Phi^\top`$ and
$`\dot V=\dot\Lambda\Phi+\Lambda\dot\Phi`$. `update_dgrad` adds
``` math
\begin{aligned}
\dot B_\Lambda&=\dot G U+G\dot U+\dot G^\top V+G^\top\dot V,\\
\dot B_\Phi&=\dot\Lambda^\top G\Lambda+
\Lambda^\top\dot G\Lambda+\Lambda^\top G\dot\Lambda,\\
\dot B_\Theta&=\dot G.
\end{aligned}
```

### Jacobian

Let $`K`$ transpose a vectorized $`p\times q`$ matrix,
$`K\operatorname{vec}(\Lambda)=\operatorname{vec}(\Lambda^\top)`$. For
column-major inputs $`(\Lambda,\Phi,\Theta)`$, `jacobian` forms the
three blocks
``` math
J_\Lambda=U\otimes I_p+(I_p\otimes V)K,\qquad
J_\Phi=\Lambda\otimes\Lambda,\qquad J_\Theta=I_{p^2}.
```
`outcomes` exposes their horizontal concatenation.

Implementation in `src/transformations/sem_cov_model.h`.
