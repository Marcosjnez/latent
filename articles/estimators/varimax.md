# 

# Varimax rotation

Varimax seeks columns in which the squared loadings vary across items.
The optimizer minimizes the negative of that variation.

Let $`\Lambda`$ contain $`p`$ items in rows and $`q`$ factors in
columns. `param` squares the loadings entrywise to obtain
$`S=\Lambda\odot\Lambda`$, then centers each column with
$`C=I_p-\mathbf1_p\mathbf1_p^\top/p`$. Thus $`CS`$ contains deviations
from the column means.

``` math
\begin{aligned}
\texttt{F}:\quad f &= -\tfrac14\|CS\|_F^2,\\
\texttt{G}:\quad G &= -\Lambda\odot(CS),\\
\texttt{dG}:\quad \dot G &= -\big[U\odot(CS)+\Lambda\odot C(2\Lambda\odot U)\big].
\end{aligned}
```

The first term in $`\dot G`$ moves the loadings themselves in direction
$`U`$. The second moves their centered squares. The same centering
operator appears in the gradient because it is symmetric and satisfies
$`C^2=C`$.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/varimax.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
