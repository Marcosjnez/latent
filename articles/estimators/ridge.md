# 

# Power penalties and ridge regularization

A penalty is an estimator component in `latent`. It adds a scalar to the
objective and contributes derivatives through the same coordinates as
the statistical estimators. `param` gathers the selected coefficients
into $`\beta`$.

For tuning constant $`\lambda\geq0`$, exponent $`r>0`$ and positive
scaling constant $`N`$, `F` evaluates
``` math
f(\beta)=\frac{\lambda}{Nr}\sum_j|\beta_j|^r.
```
Away from zero, `G` and `dG` add the coefficient gradient and its change
in direction $`u`$:
``` math
g_j=\frac{\lambda}{N}\operatorname{sign}(\beta_j)|\beta_j|^{r-1},
\qquad
\dot g_j=\frac{\lambda(r-1)}{N}|\beta_j|^{r-2}u_j .
```
At $`r=2`$, these simplify everywhere to $`g=\lambda\beta/N`$ and
$`\dot g=\lambda u/N`$. At $`r=1`$, the code uses the sign function
(zero at the origin) and makes no curvature contribution. The
absolute-value penalty has a kink there. For positive $`\lambda`$ and
$`1<r<2`$, the gradient at zero is zero, but a finite second derivative
does not exist there. For $`0<r<1`$, even the gradient fails to exist at
zero. The header evaluates the powers directly, so a zero coefficient in
these ranges can produce a nonfinite result in the corresponding
derivative.

`outcomes` reports the scalar under the name `penalty`.

Source: `src/estimators/penalties/ridge.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
