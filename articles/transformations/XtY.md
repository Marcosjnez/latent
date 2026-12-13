# 

# Product with a transposed left factor

Here \\X\\ is \\p\times q\\ and \\Y\\ is \\p\times r\\. A dot denotes
the direction in which each input moves.

### transform

\\ Z = X^\top Y. \\

### update_grad

\\ \begin{aligned} B_X &= YG^\top,\\ B_Y &= XG. \end{aligned} \\

Let \\G\\ be the incoming matrix of derivatives with respect to \\Z\\.
Under the Frobenius inner product, \\B_X\\ and \\B_Y\\ are the
contributions to the two input gradients.

### dtransforms

\\ \dot Z = \dot X^\top Y+X^\top\dot Y. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= \dot YG^\top+Y\dot G^\top,\\ \dot B_Y &=
\dot XG+X\dot G. \end{aligned} \\

Both the factors and the incoming gradient can change along a direction.

### jacobian

\\ J = \begin{bmatrix} (Y^\top\otimes I_q)K & I_r\otimes X^\top
\end{bmatrix}. \\

Stack the columns of \\X\\ followed by those of \\Y\\. Here
\\K\operatorname{vec}(X)=\operatorname{vec}(X^\top)\\. The header builds
the two blocks by using a single unit entry in \\X\\ or in \\Y\\ as each
successive direction. `outcomes` exposes \\J\\.

Implementation in `src/transformations/XtY.h`.
