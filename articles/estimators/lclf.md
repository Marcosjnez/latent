# 

# A smooth approximation to absolute loadings

This criterion sums a penalty over the entries of the loading matrix
\\\Lambda\\. It favors small loadings. Near zero, a quadratic cap gives
the penalty a continuous first derivative.

### param

For a threshold \\\epsilon\>0\\, the factory chooses \\a=\epsilon/2\\
and \\b=1/(2\epsilon)\\. The mask \\M\\ identifies entries of
\\\Lambda\\ in the quadratic region.

\\ M\_{ij}=\mathbf{1}\\\|\lambda\_{ij}\|\leq\epsilon\\. \\

### F

\\ f=\sum\_{i,j}\rho(\lambda\_{ij}),\qquad \rho(z)=\begin{cases}
a+bz^2,&\|z\|\leq\epsilon,\\ \|z\|,&\|z\|\>\epsilon. \end{cases} \\

### G

\\ G\_{ij}=\rho'(\lambda\_{ij}),\qquad \rho'(z)=\begin{cases}
z/\epsilon,&\|z\|\leq\epsilon,\\
\operatorname{sign}(z),&\|z\|\>\epsilon. \end{cases} \\

### dG

For a loading direction \\U\\, the contribution is

\\ \dot G=\frac{M\odot U}{\epsilon}. \\

The two branches agree in value and slope at the threshold. Their
curvatures differ there, and the code uses the quadratic branch at
equality.

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/lclf.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
