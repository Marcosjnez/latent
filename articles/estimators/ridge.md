# 

# Power penalties and ridge regularization

A penalty is an estimator component in `latent`. It adds a scalar to the
objective and contributes derivatives through the same coordinates as
the statistical estimators.

### param

Let \\z\\ contain the transformed parameters and \\i_j\\ index the
selected coefficients. The penalty acts on

\\ \beta_j=z\_{i_j}. \\

### F

For tuning constant \\\lambda\geq 0\\, exponent \\r\>0\\ and positive
scaling constant \\N\\, the penalty is

\\ f(\beta)=\frac{\lambda}{Nr}\sum_j\|\beta_j\|^r. \\

### G

Away from zero, the coefficient gradient is

\\ g_j=\frac{\lambda}{N}\operatorname{sign}(\beta_j)\|\beta_j\|^{r-1}.
\\

At \\r=1\\, the code uses the sign function (zero at the origin). The
absolute-value penalty has a kink there.

### dG

For a direction \\u\\ at nonzero coefficients, the directional gradient
is

\\ \dot g_j=\frac{\lambda(r-1)}{N}\|\beta_j\|^{r-2}u_j. \\

At \\r=2\\, the ridge derivatives simplify everywhere to

\\ g=\frac{\lambda}{N}\beta,\qquad \dot g=\frac{\lambda}{N}u. \\

At \\r=1\\, the code makes no curvature contribution. For positive
\\\lambda\\ and \\1\<r\<2\\, the gradient at zero is zero, but a finite
second derivative does not exist there. For \\0\<r\<1\\, even the
gradient fails to exist at zero. The header evaluates the powers
directly, so a zero coefficient in these ranges can produce a nonfinite
result in the corresponding derivative.

### outcomes

\\ \mathrm{penalty}=f(\beta). \\

Source file `src/estimators/penalties/ridge.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
