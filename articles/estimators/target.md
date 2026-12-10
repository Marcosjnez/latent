# 

# Target rotation of loadings

Let $`\Lambda`$ be the loading matrix, $`T`$ a target of the same size,
and $`W`$ a matrix of weights. A zero weight leaves its loading free to
take any value as far as this criterion is concerned. `param` stores the
weighted residual $`E=W\odot(\Lambda-T)`$, where $`\odot`$ is entrywise
multiplication.

The criterion and its derivatives have a particularly simple form:
``` math
\begin{aligned}
\texttt{F}:\quad f&=\tfrac12\|E\|_F^2,\\
\texttt{G}:\quad G&=W\odot E,\\
\texttt{dG}:\quad \dot G&=(W\odot W)\odot U .
\end{aligned}
```
Here $`U`$ perturbs $`\Lambda`$, with $`T`$ and $`W`$ held fixed. A
weight of two multiplies the corresponding squared error and curvature
by four. In loading coordinates the curvature is diagonal; a rotation
transformation can couple the coordinates later in the gradient sweep.

`outcomes` records the loss and a second scalar equal to zero. The
gradient and its directional derivative accumulate in column-major
order.

Source: `src/estimators/rotation/target.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
