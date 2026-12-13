# 

# Linear least squares

For a fixed design matrix \\X\\ and response vector \\y\\, the
coefficients \\\beta\\ minimize the residual sum of squares.

### param

The residual vector at the current coefficients is

\\ r=y-X\beta. \\

### F

\\ F=r^\top r. \\

There is no factor of \\1/2\\ or division by the number of cases. This
convention explains the factor of two in the derivatives.

### G

\\ g\_\beta=-2X^\top r. \\

At a solution, the columns of \\X\\ are orthogonal to the residual
vector.

### dG

A coefficient direction \\v\\ changes the residual by \\-Xv\\. The
Hessian action requires only matrix–vector products.

\\ \dot g\_\beta=2X^\top(Xv). \\

### outcomes

The reported scalar is the fitted residual sum of squares.

\\ \mathrm{RSS}=\sum_i r_i^2. \\

Source file `src/estimators/lreg/lreg.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
