# 

# Geomin rotation

Geomin minimizes the sum of the geometric means of the squared loadings
in each item. A row with one small loading can therefore make a small
contribution even when another loading is large.

For a $`p\times q`$ loading matrix $`\Lambda`$ and positive offset
$`\epsilon`$, let
``` math
S=\Lambda\odot\Lambda+\epsilon\mathbf1_p\mathbf1_q^\top,\quad
t=\exp\{(\log S)\mathbf1_q/q\},\quad R=\Lambda\oslash S .
```
Here logarithms, exponentials, products $`\odot`$, and quotients
$`\oslash`$ in these definitions act entrywise. Each $`t_i`$ is one
geometric mean. `param` computes it in log space with Armadillo’s
truncated log and exp operations.

`F` and `G` use
``` math
f=\mathbf1_p^\top t,\qquad G=\tfrac{2}{q}\operatorname{diag}(t)R .
```
For a loading direction $`U`$, `dG` differentiates both factors:
``` math
\begin{aligned}
\dot t&=\tfrac{2}{q}\,t\odot\big[(R\odot U)\mathbf1_q\big],\\
\dot R&=U\odot(\epsilon\mathbf1_p\mathbf1_q^\top-\Lambda\odot\Lambda)\oslash(S\odot S),\\
\dot G&=\tfrac{2}{q}\big[\operatorname{diag}(\dot t)R+\operatorname{diag}(t)\dot R\big].
\end{aligned}
```
The offset keeps the denominators positive even at a zero loading.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/geomin.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
