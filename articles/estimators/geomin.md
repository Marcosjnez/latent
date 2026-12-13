# 

# Geomin rotation

Geomin minimizes the sum of the geometric means of the squared loadings
in each item. A row with one small loading can therefore make a small
contribution even when another loading is large.

### param

For a \\p\times q\\ loading matrix \\\Lambda\\ and positive offset
\\\epsilon\\, let

\\ \begin{aligned}
S&=\Lambda\odot\Lambda+\epsilon\mathbf{1}\_p\mathbf{1}\_q^\top,\\
t&=\exp\\(\log S)\mathbf{1}\_q/q\\,\\ R&=\Lambda\oslash S. \end{aligned}
\\

Here logarithms, exponentials, products \\\odot\\ and quotients
\\\oslash\\ act entrywise. Each \\t_i\\ is one geometric mean, computed
in log space with Armadillo’s truncated log and exp operations.

### F

\\ f=\mathbf{1}\_p^\top t. \\

### G

\\ G=\frac{2}{q}\operatorname{diag}(t)R. \\

### dG

For a loading direction \\U\\, differentiate both factors of the
gradient.

\\ \begin{aligned} \dot t&=\frac{2}{q}\\t\odot\big\[(R\odot
U)\mathbf{1}\_q\big\],\\ \dot
R\_{ij}&=\frac{(\epsilon-\lambda\_{ij}^2)U\_{ij}}{S\_{ij}^2},\\ \dot
G&=\frac{2}{q}\big\[\operatorname{diag}(\dot
t)R+\operatorname{diag}(t)\dot R\big\]. \end{aligned} \\

The offset keeps the denominators positive even at a zero loading.

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/geomin.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
