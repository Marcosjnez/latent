# 

# Gaussian copula likelihood

A Gaussian copula models dependence among marginal probabilities. Its
input $`U`$ is an $`n\times q`$ matrix with entries in $`(0,1)`$,
typically obtained from continuous marginal distribution functions. Each
row represents one observation. The copula parameter is a
positive-definite correlation matrix $`R`$. This header is an
unregistered estimator prototype.

### From marginal probabilities to a loss

`choose_normcopula_loglik` takes $`U`$, the indices for $`R`$, and a
positive scaling constant $`N`$. `param` reshapes the selected
coordinates into a $`q\times q`$ matrix and mirrors its upper triangle
into its lower triangle. Unit diagonal entries must already be supplied.
It then constructs normal scores $`Z=\Phi^{-1}(U)`$ entry by entry, the
inverse $`K=R^{-1}`$ and $`\log|R|`$.

For a column vector $`z_i`$ containing the scores in row $`i`$,
`log_normcopula` evaluates

``` math
\ell_i=-\tfrac12\big\{\log|R|+z_i^\mathsf T(K-I)z_i\big\}.
```

If $`R=I`$, all the copula log densities are zero. With
$`C=Z^\mathsf T Z`$, `F` adds

``` math
F(R)=-\frac1N\sum_{i=1}^{n}\ell_i
=\frac{n\log|R|+\operatorname{tr}((K-I)C)}{2N}.
```

`outcomes` stores the unscaled log likelihood $`\sum_i\ell_i=-NF(R)`$.

### Matrix derivatives of this loss

When $`U`$ is fixed, the Frobenius gradient with respect to the
symmetric matrix $`R`$ and its directional change for symmetric
$`\dot R`$ are

``` math
G=\frac{nK-KCK}{2N},\qquad
\dot K=-K\dot R K,\qquad
\dot G=\frac{n\dot K-\dot KCK-KC\dot K}{2N}.
```

An independent off-diagonal entry copied to both triangles has
derivative $`2G_{ij}`$. A diagonal entry contributes $`G_{ii}`$ if it is
free. The mathematical log-likelihood score for one case is
$`\tfrac12(K z_i z_i^\mathsf T K-K)`$. The header omits both `G` and
`dG` and exports no observation-level scores or information matrix. The
derivatives here describe the stated loss.

Source file `src/estimators/loglik/normcopula_loglik.h`.
