# 

# Crawford–Ferguson rotation

A loading can compete with other factors for the same item, or with
other items for the same factor. The coefficient $`k`$ controls the
relative weight given to these two kinds of complexity.

Let $`\Lambda`$ have $`p`$ rows (items) and $`q`$ columns (factors).
Write $`\odot`$ for entrywise multiplication, $`S=\Lambda\odot\Lambda`$
for squared loadings and $`N_m=\mathbf1_m\mathbf1_m^\top-I_m`$. The
linear map
``` math
K(S)=(1-k)S N_q+k N_p S
```
adds the competing squared loadings. For example, $`(SN_q)_{ij}`$ sums
the other squared loadings in row $`i`$. `param` forms $`S`$ and both
sums without materializing either $`N`$.

With the Frobenius inner product
$`\langle A,B\rangle=\operatorname{tr}(A^\top B)`$, the routines
evaluate
``` math
\begin{aligned}
\texttt{F}:\quad f &= \tfrac14\langle S,K(S)\rangle,\\
\texttt{G}:\quad G &= \Lambda\odot K(S),\\
\texttt{dG}:\quad \dot G &= U\odot K(S)+\Lambda\odot K(2\Lambda\odot U).
\end{aligned}
```
Here $`U`$ is the perturbation of the loadings. The factor of four in
the loss accounts for the symmetric pair counts and the derivative of a
squared loading.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/cf.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
