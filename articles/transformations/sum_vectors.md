# 

# Sum of vectors

Let \\x_1,\ldots,x_m\\ be vectors of length \\p\\.

### transform

\\ y = \sum\_{j=1}^m x_j. \\

### update_grad

\\ b_j = g,\qquad j=1,\ldots,m. \\

The incoming output gradient \\g\\ reaches every summand.

### dtransforms

\\ \dot y = \sum\_{j=1}^m \dot x_j. \\

### update_dgrad

\\ \dot b_j = \dot g,\qquad j=1,\ldots,m. \\

The derivative of the sum is constant.

### jacobian

\\ J = \begin{bmatrix} I_p & \cdots & I_p \end{bmatrix}. \\

In stacked input coordinates the block row has \\p\\ rows and \\mp\\
columns. `outcomes` exposes this matrix as `jacobian`.

Implementation in `src/transformations/sum_vectors.h`.
