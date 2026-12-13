# 

# Log-determinant penalty relative to the average eigenvalue

This penalty compares the geometric and arithmetic means of the
eigenvalues of a symmetric positive-definite matrix \\X\\.

### param

Read the \\p\times p\\ working matrix. Denote the trace by \\t\\ and the
eigenvalues by \\d_1,\ldots,d_p\\.

\\ t=\operatorname{tr}(X)=\sum\_{j=1}^p d_j. \\

### F

For penalty weight \\\lambda\\, the loss is

\\ F=-\lambda\left\\\log\|X\|-p\log(t/p)\right\\. \\

The determinant is the product of the eigenvalues, while \\t/p\\ is
their arithmetic mean. With \\\lambda\>0\\, equal eigenvalues give zero
penalty. Multiplying \\X\\ by a positive constant cancels from the two
terms. A diagonal matrix with unequal variances can therefore have a
positive penalty here. The related [correlation
penalty](https://marcosjnez.github.io/latent/articles/estimators/logdetR.md)
standardizes each variance individually.

### G

Write \\K=X^{-1}\\ and \\I\\ for the identity.

\\ g_X=-\lambda\left(K-\frac{p}{t}I\right). \\

For example, the gradient is zero for \\X=aI\\ with \\a\>0\\, for every
choice of \\a\\.

### dG

For a symmetric direction \\\dot X\\, use \\\dot K=-K\dot X K\\ and
\\\dot t=\operatorname{tr}(\dot X)\\.

\\ \dot g_X=\lambda\left(K\dot X K-\frac{p\\\dot t}{t^2}I\right). \\

### outcomes

The same scalar enters the loss and its penalty component.

\\ \mathrm{loss}=\mathrm{penalty}=F. \\

Source file `src/estimators/cfa/logdetmat.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
