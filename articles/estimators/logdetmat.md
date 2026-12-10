# 

# Log-determinant penalty relative to the average eigenvalue

`src/estimators/cfa/logdetmat.h`

For a $`p\times p`$ symmetric positive-definite matrix $`X`$, `param`
reads the working matrix. Let $`t=\operatorname{tr}(X)`$ and let
$`\lambda`$ be the supplied weight. `F` adds

``` math
F=-\lambda\left\{\log|X|-p\log(t/p)\right\}.
```

The determinant is the product of the eigenvalues, while $`t/p`$ is
their arithmetic mean. With $`\lambda>0`$, equal eigenvalues give zero
penalty. Multiplying $`X`$ by a positive constant cancels from the two
terms. A diagonal matrix with unequal variances can therefore have a
positive penalty here. The related [correlation
penalty](https://marcosjnez.github.io/latent/articles/estimators/logdetR.md)
standardizes each variance individually.

### Gradient and directional gradient

Write $`K=X^{-1}`$ and $`I`$ for the identity. `G` uses

``` math
g_X=-\lambda\left(K-\frac p t I\right).
```

For a symmetric direction $`\dot X`$, use $`\dot K=-K\dot X K`$ and
$`\dot t=\operatorname{tr}(\dot X)`$. `dG` evaluates

``` math
\dot g_X=\lambda\left(K\dot X K-\frac{p\,\operatorname{tr}(\dot X)}{t^2}I\right).
```

For example, the gradient is zero for $`X=aI`$ with $`a>0`$, for every
choice of $`a`$. `outcomes` records $`F`$ as both the loss contribution
and its penalty component.
