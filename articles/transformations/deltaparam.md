# 

# Residual variances under delta parameterization

Let $`X`$ be a $`p\times q`$ loading matrix, $`Y`$ a $`q\times q`$
covariance matrix, and $`a`$ a length-$`p`$ input. Write $`v=f(a)`$
entry by entry. Normally $`f(t)=t`$. With `inverse_scale`,
$`f(t)=t^{-2}`$. `transform` obtains residual variances by subtracting
explained variances,
``` math
y=v-\operatorname{diag}(XYX^\top).
```

### Direction and gradient

`dtransform` gives
``` math
\dot y=f'(a)\odot\dot a-\operatorname{diag}
(\dot X YX^\top+X\dot YX^\top+XY\dot X^\top).
```
For an incoming gradient $`g`$, put $`D=\operatorname{Diag}(g)`$ and
$`T=Y+Y^\top`$. `update_grad` adds
``` math
b_a=f'(a)\odot g,\quad B_X=-DXT,\quad B_Y=-X^\top DX.
```

Put $`\dot D=\operatorname{Diag}(\dot g)`$ and
$`\dot T=\dot Y+\dot Y^\top`$. `update_dgrad` adds
``` math
\begin{aligned}
\dot b_a&=f'(a)\odot\dot g+f''(a)\odot\dot a\odot g,\\
\dot B_X&=-\dot DXT-D\dot XT-DX\dot T,\\
\dot B_Y&=-\dot X^\top DX-X^\top\dot DX-X^\top D\dot X.
\end{aligned}
```
In the direct variance parameterization $`f'=1,\ f''=0`$. In the
inverse-scale parameterization $`f'=-2/t^3,\ f''=6/t^4`$.

### Jacobian

`jacobian` forms the block row for
$`(a,\operatorname{vec}X,\operatorname{vec}Y)`$ defined by the direction
formula above. The first block is $`\operatorname{Diag}(f'(a))`$.
Writing $`x_i`$ for the transpose of row $`i`$ of $`X`$, output $`i`$
has local gradient $`-Tx_i`$ for $`x_i`$ and $`-x_i x_i^\top`$ for
$`Y`$. Other rows of $`X`$ have zero effect on output $`i`$. `outcomes`
exposes the Jacobian.

Implementation in `src/transformations/deltaparam.h`.
