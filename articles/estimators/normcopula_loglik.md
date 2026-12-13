# 

# Gaussian copula likelihood

A Gaussian copula models dependence among marginal probabilities. Its
input \\U\\ is an \\n\times q\\ matrix with entries in \\(0,1)\\,
typically obtained from continuous marginal distribution functions. Each
row represents one observation. The copula parameter is a
positive-definite correlation matrix \\R\\. This header is an
unregistered estimator prototype.

### param

`choose_normcopula_loglik` takes \\U\\, the indices for \\R\\, and a
positive scaling constant \\N\\. The code reshapes the selected
coordinates into a \\q\times q\\ matrix and mirrors its upper triangle
into its lower triangle. Unit diagonal entries must already be supplied.
The normal scores, inverse and log determinant are

\\ Z\_{ij}=\Phi^{-1}(U\_{ij}),\qquad K=R^{-1},\qquad L=\log\|R\|. \\

### F

For a column vector \\z_i\\ containing the scores in row \\i\\,
`log_normcopula` evaluates

\\ \ell_i=-\frac{1}{2}\big\\L+z_i^\top(K-I)z_i\big\\. \\

If \\R=I\\, all the copula log densities are zero. With \\C=Z^\top Z\\,
the loss is

\\ \begin{aligned} F(R)&=-\frac{1}{N}\sum\_{i=1}^{n}\ell_i\\
&=\frac{nL+\operatorname{tr}((K-I)C)}{2N}. \end{aligned} \\

### G

The prototype omits this method. When \\U\\ is fixed, the Frobenius
gradient with respect to the symmetric matrix \\R\\ is

\\ G=\frac{nK-KCK}{2N}. \\

An independent off-diagonal entry copied to both triangles has
derivative \\2G\_{ij}\\. A diagonal entry contributes \\G\_{ii}\\ if it
is free. The mathematical log-likelihood score for one case is
\\\tfrac12(K z_i z_i^\top K-K)\\.

### dG

This method is missing from the prototype. For symmetric \\\dot R\\, the
mathematical directional gradient is

\\ \begin{aligned} \dot K&=-K\dot R K,\\ \dot G&=\frac{n\dot K-\dot
KCK-KC\dot K}{2N}. \end{aligned} \\

### outcomes

The single scalar is the unscaled log likelihood.

\\ \sum_i\ell_i=-NF(R). \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/normcopula_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
