# 

# Gaussian negative log likelihood

`src/estimators/cfa/cfa_ml.h`

### From moments to the likelihood

For $`n`$ observations on $`p`$ variables, let $`m`$ and $`S`$ be the
sample mean and covariance (with divisor $`n`$), and let $`\mu`$ and
$`M`$ be their model counterparts. `param` forms the mean residual
$`\delta=m-\mu`$ and the inverse covariance $`K=M^{-1}`$. Write
$`T=S+\delta\delta^\top`$. This is the second moment about the **model**
mean. The Gaussian negative log likelihood in `F` is

``` math
F=c\{p\log(2\pi)+\log|M|+\operatorname{tr}(KT)\},\qquad c=n/2.
```

This header uses the sample size for its multiplier. The separate weight
stored in its setup does not multiply this loss. The sample covariance
need not be invertible. If the implied covariance fails the
positive-definiteness check, the header attempts an eigenvalue repair
with a lower bound of $`10^{-5}`$.

### Gradient and directional gradient

The gradients in `G` are with respect to the four **input blocks**.
Retaining derivatives with respect to the sample moments allows a
preceding estimation stage to contribute uncertainty.

``` math
g_M=c(K-KTK),\qquad g_S=cK,\qquad
g_m=2cK\delta,\qquad g_\mu=-g_m .
```

A dot denotes a change along the supplied direction. Set
$`\dot K=-K\dot M K`$, $`\dot\delta=\dot m-\dot\mu`$, and
$`\dot T=\dot S+\dot\delta\delta^\top+\delta\dot\delta^\top`$. The
Hessian action in `dG` is

``` math
\begin{aligned}
\dot g_M&=c(\dot K-\dot KTK-K\dot TK-KT\dot K),&
\dot g_S&=c\dot K,\\
\dot g_m&=2c(\dot K\delta+K\dot\delta),&
\dot g_\mu&=-\dot g_m .
\end{aligned}
```

The derivatives use the working covariance, including after repair. They
do not differentiate the eigenvalue repair itself. `outcomes` reports
the fitted loss, its negative as the log likelihood, and the residuals
$`S-M`$ and $`m-\mu`$.
