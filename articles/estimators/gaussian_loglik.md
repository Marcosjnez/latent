# 

# Gaussian coefficient penalty

This registered estimator evaluates independent normal densities at
selected *coefficients*. A coefficient contributes more to the loss as
it moves further from its specified mean, measured in units of its
specified standard deviation. The data enter the scaling through a fixed
positive sample size $`N`$.

### Coordinates and loss

Let $`b`$ collect the $`m`$ selected transformed parameters, $`\mu`$
their fixed centers and $`D=\operatorname{diag}(s_1,\ldots,s_m)`$ their
positive standard deviations. `choose_gaussian_loglik` flattens the
supplied matrices in column order, precomputes the inverse scales and
checks their dimensions. `param` computes the standardized coefficients
$`z=D^{-1}(b-\mu)`$. `F` adds the following loss,

``` math
F(b)=\frac{1}{N}\left\{\frac12 z^\mathsf Tz+
                  \sum_{j=1}^m\log s_j+\frac{m}{2}\log(2\pi)\right\}.
```

### Gradient and directional gradient

With centers and scales held fixed, the gradient accumulated by `G` and
its change along a coefficient direction $`\dot b`$ accumulated by `dG`
are

``` math
g=\frac{D^{-1}z}{N},\qquad \dot g=\frac{D^{-2}\dot b}{N}.
```

The local Hessian is therefore $`D^{-2}/N`$. For example, halving a
coefficient’s prior standard deviation multiplies its local curvature by
four. Both routines add entries at the selected transformed-parameter
indices so other contributions to the same parameters accumulate.

`outcomes` returns the normalized loss as `penalty`. The estimator
exports no observation-level score matrix. Its inherited `observed_F`
and `observed_G` call the same loss and gradient, and its inherited `E`
requires no expectation step.

Source file `src/estimators/loglik/gaussian_loglik.h`.
