# 

# Congruence with a transposed right factor

Here \\X\\ is \\p\times q\\ and \\Y\\ is \\q\times q\\. A dot denotes
the direction in which each input moves.

### transform

\\ Z = XYX^\top. \\

### update_grad

\\ \begin{aligned} B_X &= GXY^\top+G^\top XY,\\ B_Y &= X^\top GX.
\end{aligned} \\

Let \\G\\ be the incoming matrix of derivatives with respect to \\Z\\.
Under the Frobenius inner product, \\B_X\\ and \\B_Y\\ are the
contributions to the two input gradients.

With symmetric \\Y\\, \\Z\\ is symmetric. When several outputs share a
parameter index, the reverse routines use the last assigned output entry
for that index. The displayed \\G\\ and \\\dot G\\ then have zeros in
the earlier copies.

### dtransforms

\\ \dot Z = \dot X YX^\top+X\dot YX^\top+XY\dot X^\top. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= \dot GXY^\top+G(\dot XY^\top+X\dot
Y^\top)\\ &\quad +\dot G^\top XY+G^\top(\dot XY+X\dot Y),\\ \dot B_Y &=
\dot X^\top GX+X^\top\dot GX+X^\top G\dot X. \end{aligned} \\

Both the factors and the incoming gradient can change along a direction.

### jacobian

\\ J\begin{bmatrix}\operatorname{vec}(\dot X)\\ \operatorname{vec}(\dot
Y)\end{bmatrix} = \operatorname{vec}(\dot Z). \\

Matrices are stacked by columns. The product rule above gives \\\dot Z\\
for each direction. `outcomes` exposes the matrix \\J\\. The local
Jacobian is formed before mapping output entries to shared indices.

Implementation in `src/transformations/XYXt.h`.
