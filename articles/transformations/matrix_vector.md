# 

# Matrix times a vector

Let \\X\\ be a \\p\times q\\ matrix and \\v\\ a vector of length \\q\\.

### transform

\\ y = Xv. \\

### update_grad

\\ B_X = gv^\top,\qquad b_v = X^\top g. \\

The incoming gradient \\g\\ at \\y\\ contributes a matrix to the
gradient of \\X\\ and a vector to the gradient of \\v\\.

### dtransforms

\\ \dot y = \dot Xv+X\dot v. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= \dot g v^\top+g\dot v^\top,\\ \dot b_v &=
\dot X^\top g+X^\top\dot g. \end{aligned} \\

### jacobian

\\ J = \begin{bmatrix} v^\top\otimes I_p & X \end{bmatrix}. \\

The first block uses column-major coordinates for \\X\\ and the second
corresponds to \\v\\. The same matrix is available through `outcomes`.

Implementation in `src/transformations/matrix_vector.h`.
