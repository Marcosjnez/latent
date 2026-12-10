# 

# Laplace likelihood for location and scale

The Laplace density produces an absolute-deviation loss for its
location. This unregistered prototype uses a free location $`\mu`$ and a
positive scale $`s`$ for each observation $`y`$.

### Loss and gradient

`choose_laplace_loglik` supplies the selected coordinates and data
matrix. `param` reads the location block followed by the scale block.
With residual $`r=y-\mu`$, `log_laplace` and the score helpers
`dlog_laplace_mu` and `dlog_laplace_sigma` give

``` math
\ell=-\log(2s)-|r|/s,\qquad
s_\mu=\operatorname{sign}(r)/s,\qquad
s_s=-1/s+|r|/s^2 .
```

`F` sums $`-\ell`$ and `G` uses the local gradient
$`g=-(s_\mu,s_s)^\mathsf T`$. At $`r=0`$ the location derivative has a
kink. The source chooses zero from the subgradient interval
$`[-1/s,1/s]`$. `outcomes` stores the sum of the signed log densities
$`\sum\ell`$.

### Curvature away from the kink

When $`r\ne0`$, the observed Hessian of the cell loss and its
directional gradient along $`h=(\dot\mu,\dot s)^\mathsf T`$ are

``` math
H=\begin{pmatrix}
0 & \operatorname{sign}(r)/s^2\\
\operatorname{sign}(r)/s^2 & -1/s^2+2|r|/s^3
\end{pmatrix},\qquad \dot g=Hh .
```

The zero in the upper left reflects the piecewise-linear location loss.
A classical joint Hessian does not exist at $`r=0`$. The prototype omits
`dG` and exports no score or information matrix. `param` fills the two
input matrices by columns, whereas `G` packs each block by rows, which
matters for multidimensional data matrices.

Source file `src/estimators/loglik/laplace_loglik.h`.
