# 

# A smooth approximation to absolute loadings

This criterion sums a penalty over the entries of the loading matrix
$`\Lambda`$. It favors small loadings. Near zero, a quadratic cap gives
the penalty a continuous first derivative. For a threshold
$`\epsilon>0`$ the factory chooses $`a=\epsilon/2`$ and
$`b=1/(2\epsilon)`$.

`param` partitions the entries at $`|\lambda|=\epsilon`$. `F` evaluates
$`f=\sum_{ij}\rho(\lambda_{ij})`$, and `G` applies $`\rho'`$ to each
entry:
``` math
\rho(z)=\begin{cases}
\epsilon/2+z^2/(2\epsilon),&|z|\leq\epsilon,\\
|z|,&|z|>\epsilon,
\end{cases}
\qquad
\rho'(z)=\begin{cases}
z/\epsilon,&|z|\leq\epsilon,\\
\operatorname{sign}(z),&|z|>\epsilon .
\end{cases}
```
Let $`M`$ be the mask of entries in the quadratic region. For a loading
direction $`U`$, `dG` contributes
``` math
\dot G=(M\odot U)/\epsilon .
```
The two branches agree in value and slope at the threshold. Their
curvatures differ there, and the code uses the quadratic branch at
equality.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/lclf.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
