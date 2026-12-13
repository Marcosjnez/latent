# 

# Regularizing class-specific Gaussian variances

Let \\v_j\\ be the variance of Gaussian item \\j\\ in a given class and
\\d_j\\ its fixed reference variance from the R setup. The same target
is supplied across classes.

### param

With \\K\\ classes, the code sets the common weight and floors each
working variance at machine epsilon.

\\ c=\frac{\alpha}{K},\qquad v_j=\max\\v_j^{\mathrm{input}},\epsilon\\.
\\

### F

\\ F=\frac{c}{2}\sum_j\left(\log v_j+\frac{d_j}{v_j}\right). \\

Small variances are penalized by the inverse-variance term.

### G

\\ g_j=\frac{c}{2}\left(\frac{1}{v_j}-\frac{d_j}{v_j^2}\right). \\

With positive \\c\\ and \\d_j\\, the derivative vanishes at \\v_j=d_j\\.

### dG

\\ \dot
g_j=\frac{c}{2}\left(-\frac{1}{v_j^2}+\frac{2d_j}{v_j^3}\right)\dot v_j.
\\

The code substitutes the floored value into these derivatives if a
variance falls below the floor. It does not differentiate the flooring
operation.

### outcomes

\\ \mathrm{penalty}=F. \\

Source file `src/estimators/lca/bayesconst3.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
