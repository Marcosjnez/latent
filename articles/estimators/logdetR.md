# 

# Log-determinant penalty on a correlation matrix

`src/estimators/cfa/logdetR.h`

A covariance matrix can approach singularity even when every variance is
well above zero. This penalty measures the determinant after
standardizing its diagonal. For the supplied symmetric positive-definite
covariance $`X`$, define $`D=\operatorname{diag}(X_{11},\ldots,X_{pp})`$
and $`R=D^{-1/2}XD^{-1/2}`$. `param` reads $`X`$. With penalty weight
$`\lambda`$, `F` adds

``` math
F=-\lambda\log |R|
  =-\lambda\{\log|X|-\log|D|\}.
```

The determinant identity avoids constructing $`R`$. Positive changes of
measurement units leave this penalty unchanged. For $`\lambda>0`$,
diagonal $`X`$ gives zero and a small correlation determinant gives a
large penalty.

### Gradient and directional gradient

Set $`K=X^{-1}`$. The gradient in `G` follows from
$`\mathrm{d}\log|X|=\operatorname{tr}(K\,\mathrm{d}X)`$,

``` math
g_X=-\lambda(K-D^{-1}).
```

For a symmetric direction $`\dot X`$, form $`\dot D`$ by keeping just
its diagonal. `dG` evaluates

``` math
\dot g_X=\lambda\left(K\dot X K-D^{-1}\dot D D^{-1}\right).
```

The inverse calculation uses the symmetric positive-definite solver with
its approximate-solution option. The derivatives here apply to
positive-definite $`X`$. If a preceding transformation builds $`X`$ from
a Cholesky factor, the optimizer applies that transformation’s
derivatives separately. `outcomes` records $`F`$ as both the loss
contribution and its penalty component.
