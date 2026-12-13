# 

# Varimax rotation

Varimax seeks columns in which the squared loadings vary across items.
The optimizer minimizes the negative of that variation.

### param

Let \\\Lambda\\ contain \\p\\ items in rows and \\q\\ factors in
columns. Square the loadings entrywise and center each column.

\\ \begin{aligned} S&=\Lambda\odot\Lambda,\\
C&=I_p-\frac{1}{p}\mathbf{1}\_p\mathbf{1}\_p^\top. \end{aligned} \\

Thus \\CS\\ contains deviations from the column means of \\S\\.

### F

\\ f=-\frac{1}{4}\\CS\\\_F^2. \\

### G

\\ G=-\Lambda\odot(CS). \\

The same centering operator appears in the gradient because it is
symmetric and satisfies \\C^2=C\\.

### dG

\\ \begin{aligned} \dot S&=2\Lambda\odot U,\\ \dot
G&=-\big\[U\odot(CS)+\Lambda\odot(C\dot S)\big\]. \end{aligned} \\

The first term moves the loadings themselves in direction \\U\\. The
second moves their centered squares.

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/varimax.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
