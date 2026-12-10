# 

# Oblimin rotation

Oblimin measures overlap between squared loadings within an item. Its
parameter $`\gamma`$ also adjusts this overlap using the average across
items.

Let $`\Lambda`$ be the $`p\times q`$ loading matrix,
$`S=\Lambda\odot\Lambda`$, and $`\odot`$ denote entrywise
multiplication. Define
``` math
N=\mathbf1_q\mathbf1_q^\top-I_q,\qquad
C_\gamma=I_p-\tfrac{\gamma}{p}\mathbf1_p\mathbf1_p^\top,\qquad
K(S)=C_\gamma S N .
```
Multiplying by $`N`$ sums the other factors. Multiplying by $`C_\gamma`$
subtracts a fraction $`\gamma`$ of each column mean. `other_factors`
applies these two operations using row and column sums. `param` stores
$`S`$ and $`K(S)`$.

With $`\langle A,B\rangle=\operatorname{tr}(A^\top B)`$, the objective,
its gradient, and the change in gradient for a loading direction $`U`$
are
``` math
\begin{aligned}
f &= \tfrac14\langle S,K(S)\rangle &&(\texttt{F}),\\
G &= \Lambda\odot K(S) &&(\texttt{G}),\\
\dot G &= U\odot K(S)+\Lambda\odot K(2\Lambda\odot U) &&(\texttt{dG}).
\end{aligned}
```
When $`\gamma=0`$, only the within-item overlap contributes.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/oblimin.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
