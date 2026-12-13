# 

# Regularizing class-specific Gaussian covariance matrices

For one class, let \\\Sigma\\ be the \\J\times J\\ covariance of a
multivariate Gaussian item block and \\D\\ a fixed target. The R setup
supplies a diagonal \\D\\ containing marginal reference variances.

### param

Given \\K\\ classes, the code reads \\\Sigma\\ and calculates its
inverse and log determinant.

\\ c=\frac{\alpha}{K},\qquad A=\Sigma^{-1},\qquad L=\log\|\Sigma\|. \\

If the input covariance fails the positive-definiteness check, the
header attempts an eigenvalue repair with a floor of \\10^{-5}\\. The
formulas use the resulting working covariance and do not differentiate
that repair.

### F

\\ F=\frac{c}{2}\big\\L+\operatorname{tr}(DA)\big\\. \\

The sample size does not separately multiply the penalty. When \\D\\ is
positive definite, \\\Sigma=D\\ is a stationary point. For one item this
expression reduces to the [Gaussian variance
penalty](https://marcosjnez.github.io/latent/articles/estimators/bayesconst3.md).

### G

The symmetric matrix gradient is stored in column order.

\\ g\_\Sigma=\frac{c}{2}(A-ADA). \\

### dG

For a symmetric direction \\\dot\Sigma\\, the Hessian action is

\\ \begin{aligned} \dot A&=-A\dot\Sigma A,\\ \dot
g\_\Sigma&=\frac{c}{2}(\dot A-\dot A D A-A D\dot A). \end{aligned} \\

### outcomes

\\ \mathrm{penalty}=F. \\

Source file `src/estimators/lca/bayesconst4.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
