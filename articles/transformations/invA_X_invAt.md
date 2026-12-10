# 

# Propagating a covariance through structural paths

Let $`B`$ and $`X`$ be square matrices of the same size, $`A=I-B`$, and
$`Q=A^{-1}`$. In a covariance model, $`X`$ describes disturbances and
$`Q`$ propagates them through structural paths. `transform` computes
$`S=QXQ^\top`$ by solving linear systems with $`A`$.

### Direction and gradient

Put $`K=Q\dot B`$, so $`\dot Q=KQ`$. `dtransform` gives
``` math
\dot S=KS+SK^\top+Q\dot XQ^\top.
```
For an incoming matrix gradient $`G`$, define $`T=GS^\top+G^\top S`$.
`update_grad` adds
``` math
B_B=Q^\top T,\qquad B_X=Q^\top GQ.
```
For `update_dgrad`, first take
$`\dot T=\dot G S^\top+G\dot S^\top+\dot G^\top S+G^\top\dot S`$. The
contributions are
``` math
\begin{aligned}
\dot B_B&=\dot Q^\top T+Q^\top\dot T,\\
\dot B_X&=\dot Q^\top GQ+Q^\top\dot GQ+Q^\top G\dot Q.
\end{aligned}
```

### Jacobian and shared coordinates

For a unit direction $`E_{ij}=e_i e_j^\top`$, the column of `jacobian`
for $`B_{ij}`$ is $`\operatorname{vec}(QE_{ij}S+SE_{ij}^\top Q^\top)`$.
The column for $`X_{ij}`$ is $`\operatorname{vec}(QE_{ij}Q^\top)`$. The
$`B`$ block precedes the $`X`$ block, and each uses column-major order.
`outcomes` exposes the matrix. The reverse routines divide the gradient
of a repeated output index equally among its occurrences and accumulate
repeated input contributions.

### Reusing the factorization

`evaluate` factorizes the finite, nonsingular $`A`$ as $`PA=LU`$.
`solve_A` solves with $`L,U`$ and the permutation $`P`$, for several
right-hand sides at once. In ordinary mode it applies $`Q`$ and in
transpose mode it applies $`Q^\top`$. `sandwich` applies the chosen
solve twice, transposing between applications. For a matrix $`M`$ its
two modes give $`QMQ^\top`$ and $`Q^\top MQ`$, respectively. These are
exactly the operations needed for the covariance value and its reverse
derivative.

Implementation in `src/transformations/invA_X_invAt.h`.
