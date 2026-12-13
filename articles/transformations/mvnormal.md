# 

# Multivariate Gaussian log densities

This transformation accepts a mean vector and a full covariance matrix
for each class. For one case and class, restrict the data, mean \\\mu\\
and covariance \\\Sigma\\ to the \\m\\ observed variables. Write
\\r=y-\mu\\ for the residual, \\K=\Sigma^{-1}\\ for the precision and
\\L_0\\ for the corresponding entry of the running case-by-class log
density.

### transform

\\ \begin{aligned} \ell &=
-\frac{1}{2}\left\\m\log(2\pi)+\log\|\Sigma\|+r^\top Kr\right\\,\\ L &=
L_0+\ell. \end{aligned} \\

A fully missing case adds zero. Cases sharing an observation pattern
reuse the same precision matrix within a class.

The derivatives below assume a positive-definite covariance matrix. The
value routine attempts an eigenvalue repair with a lower bound of
\\10^{-5}\\ when the input covariance fails the positive-definiteness
check. The scores use the repaired covariance without differentiating
that repair.

### update_grad

\\ \begin{aligned} a &= Kr,\qquad B = \tfrac12(aa^\top-K),\\ b\_\mu &= g
a,\qquad B\_\Sigma = g B. \end{aligned} \\

For the incoming derivative \\g\\ at this case and class, multiply the
mean and covariance scores \\a,B\\ by \\g\\. Add the contributions to
the observed positions of the full class mean and covariance gradients.
Contributions accumulate over cases. The running log-density input
shares the accumulator coordinates and carries its incoming gradient
directly.

### dtransforms

\\ \dot L = \dot L_0+a^\top\dot\mu+\langle B,\dot\Sigma\rangle. \\

Here \\\langle B,H\rangle=\operatorname{tr}(B^\top H)\\ is the Frobenius
inner product.

### update_dgrad

\\ \begin{aligned} \dot K &= -K\dot\Sigma K,\\ \dot a &=
-K(\dot\mu+\dot\Sigma a),\\ \dot B &= \tfrac12(\dot a a^\top+a\dot
a^\top-\dot K),\\ \dot b\_\mu &= \dot g a+g\dot a,\\ \dot B\_\Sigma &=
\dot g B+g\dot B. \end{aligned} \\

### jacobian

\\ \begin{aligned} J\_{\mu,\mathrm{obs}} &= a^\top,\\
J\_{\Sigma,\mathrm{obs}} &= \operatorname{vec}(B)^\top,\\ J\_{L_0} &= I.
\end{aligned} \\

The first two expressions give the observed parameter columns for this
row. The covariance block uses full, column-major matrix coordinates.
The final block is the identity for the running log densities.
`outcomes` exposes the Jacobian.

### initialize_patterns

`initialize_patterns` groups cases by their set of finite responses and
records their original row positions. The value routine also caches the
log densities, precisions and mean scores. It reuses them if both the
class means and covariance parameters have exactly the same values. A
changed running log density is still added on every call.

Implementation in `src/transformations/mvnormal.h`.
