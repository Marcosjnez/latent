# 

# Laplace likelihood for location and scale

The Laplace density produces an absolute-deviation loss for its
location. This unregistered prototype uses a free location \\\mu\\ and a
positive scale \\s\\ for each observation \\y\\.

### param

`choose_laplace_loglik` supplies the selected coordinates and data
matrix. Read the location block followed by the scale block. With
residual \\r\\, `log_laplace` gives the cell log density

\\ r=y-\mu,\qquad \ell=-\log(2s)-\frac{\|r\|}{s}. \\

### F

\\ F=-\sum\_{i,j}\ell\_{ij}. \\

### G

The helpers `dlog_laplace_mu` and `dlog_laplace_sigma` supply the
scores. Negating the scores gives the local loss gradient.

\\ \begin{aligned} s\_\mu&=\frac{\operatorname{sign}(r)}{s},\\
s_s&=-\frac{1}{s}+\frac{\|r\|}{s^2},\\ g&=-(s\_\mu,s_s)^\top.
\end{aligned} \\

At \\r=0\\ the location loss has a kink. The source chooses zero from
the subgradient interval \\\[-1/s,1/s\]\\. `param` fills each block in
column order and `G` packs its derivatives in row order, which can
permute derivatives of matrix-shaped inputs.

### dG

This method is missing from the prototype. When \\r\ne0\\, the observed
Hessian of the cell loss and its directional gradient along
\\h=(\dot\mu,\dot s)^\top\\ are

\\ \begin{aligned} H&=\begin{pmatrix} 0 & \operatorname{sign}(r)/s^2\\
\operatorname{sign}(r)/s^2 & -1/s^2+2\|r\|/s^3 \end{pmatrix},\\\[4pt\]
\dot g&=Hh. \end{aligned} \\

The zero in the upper left reflects the piecewise-linear location loss.
A classical joint Hessian does not exist at \\r=0\\.

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/laplace_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
