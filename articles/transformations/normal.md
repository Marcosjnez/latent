# 

# Univariate Gaussian log densities

The transformation adds conditionally independent Gaussian indicator
contributions to a running case-by-class log-density matrix \\L_0\\. For
case \\i\\, indicator \\j\\ and class \\k\\, use the mean
\\\mu=\mu\_{jk}\\, variance \\v=v\_{jk}\\ and residual
\\r=y\_{ij}-\mu\\. Write \\\mathcal O_i\\ for the indicators observed in
case \\i\\.

### transform

\\ \begin{aligned} \ell\_{ijk} &= -\frac{1}{2}\left\\\log(2\pi)+\log
v+\frac{r^2}{v}\right\\,\\ L\_{ik} &= (L_0)\_{ik}+\sum\_{j\in\mathcal
O_i}\ell\_{ijk}. \end{aligned} \\

The implementation floors small variances at machine epsilon. The
derivative formulas use the resulting variance and omit the derivative
of the clipping operation.

### update_grad

\\ \begin{aligned} a &= \frac{r}{v},\qquad b = \frac{r^2-v}{2v^2},\\
(B\_\mu,B_v)\_{jk} &= \sum\_{i:\\ j\in\mathcal O_i} G\_{ik}(a,b).
\end{aligned} \\

For each observed response, \\a\\ and \\b\\ are the mean and variance
scores. The incoming gradient \\G\\ at \\L\\ weights the contribution to
each pair of input gradients. The derivative with respect to the running
log density is the identity. Its incoming gradient already occupies the
accumulator coordinates in the package pipeline.

### dtransforms

\\ \dot L\_{ik} = (\dot L_0)\_{ik}+ \sum\_{j\in\mathcal
O_i}(a\dot\mu\_{jk}+b\dot v\_{jk}). \\

### update_dgrad

\\ \begin{aligned} \dot a &= -\frac{\dot\mu}{v}-\frac{r\dot v}{v^2},\\
\dot b &= -\frac{r\dot\mu}{v^2}+\frac{(v/2-r^2)\dot v}{v^3},\\ (\dot
B\_\mu,\dot B_v)\_{jk} &= \sum\_{i:\\ j\in\mathcal O_i} \left\\\dot
G\_{ik}(a,b)+G\_{ik}(\dot a,\dot b)\right\\. \end{aligned} \\

### jacobian

\\ \begin{aligned} \frac{\partial L\_{ik}}{\partial(\mu\_{jk},v\_{jk})}
&= \begin{cases} (a,b) & j\in\mathcal O_i,\\ (0,0) & j\notin\mathcal
O_i, \end{cases}\\ J\_{L_0} &= I\_{nK}. \end{aligned} \\

Row \\(i,k)\\ has zero derivatives for parameters of other classes. With
\\n\\ cases and \\K\\ classes, the final \\nK\\ columns give the
identity block for \\L_0\\. `outcomes` exposes this Jacobian.

Implementation in `src/transformations/normal.h`.
