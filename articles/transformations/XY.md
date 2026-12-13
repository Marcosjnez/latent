# 

# Product of two matrices

Here \\X\\ is \\p\times q\\ and \\Y\\ is \\q\times q\\. A dot denotes
the direction in which each input moves.

### transform

\\ Z = XY. \\

### update_grad

\\ \begin{aligned} B_X &= GY^\top,\\ B_Y &= X^\top G. \end{aligned} \\

Let \\G\\ be the incoming matrix of derivatives with respect to \\Z\\.
Under the Frobenius inner product, \\B_X\\ and \\B_Y\\ are the
contributions to the two input gradients.

### dtransforms

\\ \dot Z = \dot X Y+X\dot Y. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= \dot GY^\top+G\dot Y^\top,\\ \dot B_Y &=
\dot X^\top G+X^\top\dot G. \end{aligned} \\

Both the factors and the incoming gradient can change along a direction.

### jacobian

\\ J = \begin{bmatrix} Y^\top\otimes I_p & I_q\otimes X \end{bmatrix}.
\\

Stack the columns of \\X\\ followed by those of \\Y\\. The first block
maps \\\operatorname{vec}(\dot X)\\ to \\\operatorname{vec}(\dot X Y)\\
and the second maps \\\operatorname{vec}(\dot Y)\\ to
\\\operatorname{vec}(X\dot Y)\\. `outcomes` exposes this matrix.

Implementation in `src/transformations/XY.h`.
