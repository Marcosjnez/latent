# 

# Target rotation of loadings and factor associations

Extended target rotation can encourage both a loading pattern and a
pattern of factor associations. Let \\\Lambda\\ be \\p\times q\\ and let
\\\Psi\\ be \\q\times q\\. Each block has a target
(\\T\_\Lambda,T\_\Psi\\) and a same-size matrix of weights
(\\W\_\Lambda,W\_\Psi\\). The scalar \\w\\ sets the importance of the
second block.

### param

Form the two residuals by multiplying each difference by its weight,
entry by entry.

\\ \begin{aligned} E\_\Lambda&=W\_\Lambda\odot(\Lambda-T\_\Lambda),\\
E\_\Psi&=W\_\Psi\odot(\Psi-T\_\Psi). \end{aligned} \\

### F

\\ f=\frac{1}{2}\\E\_\Lambda\\\_F^2+\frac{w}{2}\\E\_\Psi\\\_F^2. \\

The norm sums over the supplied **full** \\\Psi\\ matrix. If both
entries of a symmetric pair have positive weights, both enter this sum.

### G

\\ \begin{aligned} G\_\Lambda&=W\_\Lambda\odot E\_\Lambda,\\
G\_\Psi&=wW\_\Psi\odot E\_\Psi. \end{aligned} \\

Shared upstream coordinates receive the contributions from both entries
through the transformation graph.

### dG

For directions \\U\\ in the loadings and \\V\\ in the factor
associations,

\\ \begin{aligned} \dot G\_\Lambda&=(W\_\Lambda\odot W\_\Lambda)\odot
U,\\ \dot G\_\Psi&=w(W\_\Psi\odot W\_\Psi)\odot V. \end{aligned} \\

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/xtarget.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
