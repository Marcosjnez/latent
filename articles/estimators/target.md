# 

# Target rotation of loadings

Let \\\Lambda\\ be the loading matrix, \\T\\ a target of the same size,
and \\W\\ a matrix of weights. A zero weight leaves its loading free to
take any value as far as this criterion is concerned.

### param

The weighted residual uses entrywise multiplication \\\odot\\.

\\ E=W\odot(\Lambda-T). \\

### F

\\ f=\frac{1}{2}\\E\\\_F^2. \\

### G

\\ G=W\odot E. \\

### dG

For a perturbation \\U\\ of \\\Lambda\\, with \\T\\ and \\W\\ held
fixed,

\\ \dot G=(W\odot W)\odot U. \\

A weight of two multiplies the corresponding squared error and curvature
by four. In loading coordinates the curvature is diagonal. A rotation
transformation can couple the coordinates later in the gradient sweep.

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/target.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
