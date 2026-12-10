# 

# Regularizing class-specific Gaussian variances

`src/estimators/lca/bayesconst3.h`

Let $`v_j`$ be the variance of Gaussian item $`j`$ in a given class and
$`d_j`$ its fixed reference variance from the R setup. The same target
is supplied across classes. With $`K`$ classes, `param` sets
$`c=\alpha/K`$ and floors each working variance at machine epsilon.

### Penalty and derivatives

`F` adds

``` math
F=\frac c2\sum_j\{\log v_j+d_j/v_j\}.
```

With positive $`c`$ and $`d_j`$, the derivative vanishes at $`v_j=d_j`$.
Small variances are penalized by the inverse-variance term. For an
interior value, `G` and `dG` are

``` math
g_j=\frac c2\left(\frac1{v_j}-\frac{d_j}{v_j^2}\right),
\qquad
\dot g_j=\frac c2\left(-\frac1{v_j^2}+\frac{2d_j}{v_j^3}\right)\dot v_j .
```

The code substitutes the floored value into these derivatives if a
variance falls below the floor. It does not differentiate the flooring
operation. `outcomes` returns $`F`$ under the name `penalty`.
