# 

# Log-determinant penalty on a correlation matrix

A covariance matrix can approach singularity even when every variance is
well above zero. This penalty measures the determinant after
standardizing its diagonal.

### param

Read the supplied symmetric positive-definite covariance \\X\\. Write
\\D\\ for the matrix of variances and \\R\\ for the corresponding
correlation matrix.

\\ \begin{aligned} D&=\operatorname{diag}(X\_{11},\ldots,X\_{pp}),\\
R&=D^{-1/2}XD^{-1/2}. \end{aligned} \\

### F

For penalty weight \\\lambda\\, the determinant identity avoids
constructing \\R\\.

\\ \begin{aligned} F&=-\lambda\log \|R\|\\
&=-\lambda\big\\\log\|X\|-\log\|D\|\big\\. \end{aligned} \\

Positive changes of measurement units leave this penalty unchanged. For
\\\lambda\>0\\, diagonal \\X\\ gives zero and a small correlation
determinant gives a large penalty.

### G

Set \\K=X^{-1}\\. The gradient follows from
\\\mathrm{d}\log\|X\|=\operatorname{tr}(K\\\mathrm{d}X)\\.

\\ g_X=-\lambda(K-D^{-1}). \\

### dG

For a symmetric direction \\\dot X\\, form \\\dot D\\ by keeping just
its diagonal.

\\ \dot g_X=\lambda\left(K\dot X K-D^{-1}\dot D D^{-1}\right). \\

The inverse calculation uses the symmetric positive-definite solver with
its approximate-solution option. The derivatives here apply to
positive-definite \\X\\. If a preceding transformation builds \\X\\ from
a Cholesky factor, the optimizer applies that transformation’s
derivatives separately.

### outcomes

The same scalar enters the loss and its penalty component.

\\ \mathrm{loss}=\mathrm{penalty}=F. \\

Source file `src/estimators/cfa/logdetR.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
