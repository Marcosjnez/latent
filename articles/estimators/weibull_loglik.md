# 

# Weibull likelihood for shape and scale

This unregistered prototype describes positive data \\y\\ using a
Weibull shape \\k\>0\\ and scale \\\lambda\>0\\. At \\k=1\\ the density
is exponential with mean \\\lambda\\.

### param

`choose_weibull_loglik` reads the data and parameter indices. `param`
reshapes the first block into shapes and the second into scales. Define

\\ t=\log(y/\lambda),\qquad z=(y/\lambda)^k=\exp(kt). \\

### F

The cell log density from `log_weibull` and the loss across cells are

\\ \begin{aligned} \ell&=\log k-\log\lambda+(k-1)t-z,\\
F&=-\sum\_{i,j}\ell\_{ij}. \end{aligned} \\

### G

The two score helpers `dlog_weibull_k` and `dlog_weibull_lambda` give
the components needed for the loss gradient.

\\ \begin{aligned} s_k&=\frac{1}{k}+(1-z)t,\\
s\_\lambda&=\frac{k}{\lambda}(z-1),\\ g&=-(s_k,s\_\lambda)^\top.
\end{aligned} \\

`param` fills each block in column order and `G` packs its derivatives
in row order, which can permute derivatives of matrix-shaped inputs.

### dG

This method is missing from the prototype. For \\h=(\dot
k,\dot\lambda)^\top\\, the mathematical directional gradient of the cell
loss is \\\dot g=Hh\\, where

\\ H= \begin{pmatrix} k^{-2}+zt^2 & (1-z-kzt)/\lambda\\
(1-z-kzt)/\lambda & k\big((k+1)z-1\big)/\lambda^2 \end{pmatrix}. \\

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/weibull_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
