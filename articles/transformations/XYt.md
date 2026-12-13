# 

# Product with a transposed right factor

Here \\X\\ is \\p\times q\\ and \\Y\\ is \\q\times q\\. A dot denotes
the direction in which each input moves.

### transform

\\ Z = XY^\top. \\

### update_grad

\\ \begin{aligned} B_X &= GY,\\ B_Y &= G^\top X. \end{aligned} \\

Let \\G\\ be the incoming matrix of derivatives with respect to \\Z\\.
Under the Frobenius inner product, \\B_X\\ and \\B_Y\\ are the
contributions to the two input gradients.

### dtransforms

\\ \dot Z = \dot X Y^\top+X\dot Y^\top. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= \dot GY+G\dot Y,\\ \dot B_Y &= \dot
G^\top X+G^\top\dot X. \end{aligned} \\

Both the factors and the incoming gradient can change along a direction.

### jacobian

\\ J = \begin{bmatrix} Y\otimes I_p & (I_q\otimes X)K \end{bmatrix}. \\

Stack the columns of \\X\\ followed by those of \\Y\\. The permutation
matrix \\K\\ satisfies
\\K\operatorname{vec}(Y)=\operatorname{vec}(Y^\top)\\. `outcomes`
exposes this matrix \\J\\.

Implementation in `src/transformations/XYt.h`.
