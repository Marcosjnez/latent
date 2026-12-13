# 

# Diagonally weighted least squares for means and covariances

Let \\S\\ and \\m\\ be the sample covariance and mean, and \\M\\ and
\\\mu\\ their model-implied counterparts. \\W\\ has **one weight per
matrix entry**. \\V\\ is the diagonal matrix of mean weights.

### param

The covariance and mean residuals are

\\ E=S-M,\qquad e=m-\mu. \\

### F

With group weight \\w\\, the discrepancy is

\\ F=\frac{w}{2}\big\\\langle E,W\odot E\rangle+e^\top V e\big\\. \\

Here \\\odot\\ multiplies matching entries and \\\langle
A,B\rangle=\operatorname{tr}(A^\top B)\\. The covariance sum covers the
entire supplied matrix, including both copies of a symmetric entry. Its
weights determine their combined contribution.

### G

\\ \begin{aligned} g_S&=w(W\odot E),& g_M&=-g_S,\\ g_m&=wVe,&
g\_\mu&=-g_m. \end{aligned} \\

Hence an overpredicted mean contributes a positive gradient to its
fitted mean.

### dG

For a direction in the four blocks, the weights stay fixed.

\\ \begin{aligned} \dot g_S&=w\\W\odot(\dot S-\dot M)\\,& \dot
g_M&=-\dot g_S,\\ \dot g_m&=wV(\dot m-\dot\mu),& \dot g\_\mu&=-\dot g_m.
\end{aligned} \\

### outcomes

The estimator returns \\E\\ and \\e\\. Let \\S_0\\ be \\S\\ with its
diagonal set to zero. The reported reference discrepancies omit the
group multiplier.

\\ F\_{\mathrm{indep}}=\frac{1}{2}\langle S_0,W\odot S_0\rangle,\qquad
F\_{\mathrm{sat}}=0. \\

The log-likelihood output positions contain zeros because the objective
is a least-squares discrepancy.

Source file `src/estimators/cfa/cfa_dwls.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
