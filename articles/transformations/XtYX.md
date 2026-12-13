# 

# Congruence with a transposed left factor

Here \\X\\ is \\p\times q\\ and \\Y\\ is \\p\times p\\. A dot denotes
the direction in which each input moves.

### transform

\\ Z = X^\top YX. \\

### update_grad

\\ \begin{aligned} B_X &= YXG^\top+Y^\top XG,\\ B_Y &= XGX^\top.
\end{aligned} \\

Let \\G\\ be the incoming matrix of derivatives with respect to \\Z\\.
Under the Frobenius inner product, \\B_X\\ and \\B_Y\\ are the
contributions to the two input gradients.

With symmetric \\Y\\, \\Z\\ is symmetric. When several outputs share a
parameter index, the reverse routines use the last assigned output entry
for that index. The displayed \\G\\ and \\\dot G\\ then have zeros in
the earlier copies.

### dtransforms

\\ \dot Z = \dot X^\top YX+X^\top\dot Y X+X^\top Y\dot X. \\

### update_dgrad

\\ \begin{aligned} \dot B_X &= (\dot YX+Y\dot X)G^\top+YX\dot G^\top\\
&\quad +(\dot Y^\top X+Y^\top\dot X)G+Y^\top X\dot G,\\ \dot B_Y &= \dot
XGX^\top+X\dot GX^\top+XG\dot X^\top. \end{aligned} \\

Both the factors and the incoming gradient can change along a direction.

### jacobian

\\ J\begin{bmatrix}\operatorname{vec}(\dot X)\\ \operatorname{vec}(\dot
Y)\end{bmatrix} = \operatorname{vec}(\dot Z). \\

Matrices are stacked by columns. The product rule above gives \\\dot Z\\
for each direction. `outcomes` exposes the matrix \\J\\. The local
Jacobian is formed before mapping output entries to shared indices.

Implementation in `src/transformations/XtYX.h`.
