# 

# Weibull likelihood for shape and scale

This unregistered prototype describes positive data $`y`$ using a
Weibull shape $`k>0`$ and scale $`\lambda>0`$. At $`k=1`$ the density is
exponential with mean $`\lambda`$.

### Cell loss and gradient

`choose_weibull_loglik` reads the data and parameter indices. `param`
reshapes the first block into shapes and the second into scales. Define
$`t=\log(y/\lambda)`$ and $`z=(y/\lambda)^k=\exp(kt)`$. The cell log
density from `log_weibull` is

``` math
\ell=\log k-\log\lambda+(k-1)t-z.
```

The two score helpers `dlog_weibull_k` and `dlog_weibull_lambda` give

``` math
s_k=\frac1k+(1-z)t,\qquad s_\lambda=\frac{k}{\lambda}(z-1).
```

`F` adds $`-\sum\ell`$, `G` uses the loss gradient
$`g=-(s_k,s_\lambda)^\mathsf T`$ in each cell and `outcomes` stores
$`\sum\ell`$.

### Directional curvature

For $`h=(\dot k,\dot\lambda)^\mathsf T`$, the mathematical directional
gradient of the cell loss is $`\dot g=Hh`$, where

``` math
H=
\begin{pmatrix}
 k^{-2}+zt^2 & (1-z-kzt)/\lambda\\
 (1-z-kzt)/\lambda & k\big((k+1)z-1\big)/\lambda^2
\end{pmatrix}.
```

The prototype omits `dG` and exports no observation-level scores or
information matrix. When both data dimensions exceed one, the column
ordering of `param` and row ordering of `G` can place derivatives in
different coordinates.

Source file `src/estimators/loglik/weibull_loglik.h`.
