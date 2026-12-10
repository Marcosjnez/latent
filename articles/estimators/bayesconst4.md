# 

# Regularizing class-specific Gaussian covariance matrices

`src/estimators/lca/bayesconst4.h`

For one class, let $`\Sigma`$ be the $`J\times J`$ covariance of a
multivariate Gaussian item block and $`D`$ a fixed target. The R setup
supplies a diagonal $`D`$ containing marginal reference variances. With
$`K`$ classes, write $`c=\alpha/K`$. The sample size does not separately
multiply the penalty.

### Penalty and derivatives

`param` reads $`\Sigma`$ and calculates $`A=\Sigma^{-1}`$ and
$`\log|\Sigma|`$. `F` adds

``` math
F=\frac c2\{\log|\Sigma|+\operatorname{tr}(DA)\}.
```

When $`D`$ is positive definite, $`\Sigma=D`$ is a stationary point. For
one item this expression reduces to the [Gaussian variance
penalty](https://marcosjnez.github.io/latent/articles/estimators/bayesconst3.md).
`G` computes the symmetric matrix gradient and stores its entries in
column order,

``` math
g_\Sigma=\frac c2(A-ADA).
```

For a symmetric direction $`\dot\Sigma`$, `dG` first forms
$`\dot A=-A\dot\Sigma A`$. The Hessian action is

``` math
\dot g_\Sigma=\frac c2(\dot A-\dot A D A-A D\dot A).
```

If the input covariance fails the positive-definiteness check, the
header attempts an eigenvalue repair with a floor of $`10^{-5}`$. The
formulas use the resulting working covariance and do not differentiate
that repair. `outcomes` returns $`F`$ under the name `penalty`.
