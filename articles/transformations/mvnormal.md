# 

# Multivariate Gaussian log densities

This transformation accepts a mean vector and a full covariance matrix
for each class. For one case and class, restrict the data, mean $`\mu`$
and covariance $`\Sigma`$ to the observed variables. With residual
$`r=y-\mu`$, precision $`K=\Sigma^{-1}`$ and $`m`$ observed variables,
`transform` adds
``` math
\ell=-\tfrac12\{m\log(2\pi)+\log|\Sigma|+r^\top Kr\}
```
to the corresponding entry of the running case-by-class log density
$`L_0`$. A fully missing case adds zero. Cases sharing an observation
pattern reuse the same precision matrix within a class.

### Scores and forward direction

The local mean and covariance scores are
``` math
a=Kr,\qquad B=\tfrac12(aa^\top-K).
```
Using the Frobenius inner product
$`\langle B,H\rangle=\operatorname{tr}(B^\top H)`$, `dtransform` gives
``` math
\dot L=\dot L_0+a^\top\dot\mu+\langle B,\dot\Sigma\rangle
```
for that case and class. `jacobian` places $`a^\top`$ and
$`\operatorname{vec}(B)^\top`$ in the observed parameter columns, and
adds an identity block for $`L_0`$. The covariance block uses full,
column-major matrix coordinates. `outcomes` exposes the Jacobian.

### Sending the gradient back

Let $`g`$ be the incoming derivative at this case and class.
`update_grad` adds $`g a`$ and $`g B`$ into the observed positions of
the full class mean and covariance gradients. Contributions accumulate
over cases. The running log-density input shares the accumulator
coordinates and carries its incoming gradient directly.

For `update_dgrad` compute
``` math
\dot K=-K\dot\Sigma K,\quad
\dot a=-K(\dot\mu+\dot\Sigma a),\quad
\dot B=\tfrac12(\dot a a^\top+a\dot a^\top-\dot K).
```
The corresponding additions are $`\dot g a+g\dot a`$ and
$`\dot g B+g\dot B`$.

These are smooth positive-definite covariance derivatives. The value
routine attempts an eigenvalue repair with a lower bound of $`10^{-5}`$
when the input covariance fails the positive-definiteness check. The
scores use the repaired covariance without differentiating that repair.

`initialize_patterns` groups cases by their set of finite responses and
records their original row positions. The value routine also caches the
log densities, precisions and mean scores. It reuses them if both the
class means and covariance parameters have exactly the same values. A
changed running log density is still added on every call.

Implementation in `src/transformations/mvnormal.h`.
