# 

# Normal-theory maximum-likelihood discrepancy

`src/estimators/cfa/cfa_fml.h`

### Fitted moments and loss

For one group or missingness pattern, let $`m,S`$ denote the sample mean
and covariance of its $`p`$ observed variables, and $`\mu,M`$ their
fitted values. The setup supplies the weight $`w`$ and the number of
cases $`n`$. `param` symmetrizes the sample covariance, checks positive
definiteness, and forms $`K=M^{-1}`$ and $`\delta=m-\mu`$. Write
$`T=S+\delta\delta^\top`$. If $`M`$ fails the check, the code attempts
to repair its eigenvalues with a floor of $`10^{-5}`$.

For positive-definite $`S`$, `F` adds the weighted discrepancy

``` math
F=w\{\log|M|+\operatorname{tr}(KT)-\log|S|-p\}.
```

The last two terms set the covariance discrepancy to zero when $`M=S`$.
If $`S`$ is singular or indefinite, the implementation drops both terms.
The model likelihood itself remains available.

### First and second derivatives

Let $`A=S^{-1}`$ when $`S`$ is positive definite, and set $`A=0`$ in the
other branch. `G` adds the following derivatives in transformed
coordinates.

``` math
g_M=w(K-KTK),\quad g_S=w(K-A),\quad
g_m=2wK\delta,\quad g_\mu=-g_m .
```

For `dG` use $`\dot K=-K\dot M K`$, $`\dot\delta=\dot m-\dot\mu`$, and
$`\dot T=\dot S+\dot\delta\delta^\top+\delta\dot\delta^\top`$. Then

``` math
\begin{aligned}
\dot g_M&=w(\dot K-\dot KTK-K\dot TK-KT\dot K),&
\dot g_S&=w(\dot K+A\dot S A),\\
\dot g_m&=2w(\dot K\delta+K\dot\delta),&
\dot g_\mu&=-\dot g_m .
\end{aligned}
```

These expressions describe the active branch and treat a repaired
covariance as the working matrix.

### Reported quantities

`outcomes` returns residuals $`S-M`$ and $`\delta`$. Its fitted Gaussian
log likelihood is $`-n\{p\log(2\pi)+\log|M|+\operatorname{tr}(KT)\}/2`$.
For the independence reference it evaluates the fitted expression with
identity covariance, retaining the mean residual. The saturated
reference uses $`M=S`$ for the covariance discrepancy, giving
$`w\delta^\top K\delta`$ as the reported reference loss and
$`-n\{p\log(2\pi)+\log|S|+p\}/2`$ as the saturated log likelihood.
Saturated quantities are unavailable when $`S`$ fails the
positive-definiteness check.
