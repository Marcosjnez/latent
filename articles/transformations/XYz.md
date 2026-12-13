# 

# Two matrices applied to a vector

Let \\X\\ be a \\p\times q\\ matrix, \\Y\\ a \\q\times r\\ matrix, and
\\z\\ a vector of length \\r\\. Introduce the intermediate vector \\w\\
to apply the two matrices in turn.

### transform

\\ w = Yz,\qquad y = Xw. \\

### update_grad

\\ \begin{aligned} B_X &= gw^\top,\\ B_Y &= bz^\top,\\ b_z &= Y^\top b.
\end{aligned} \\

Here \\g\\ is the incoming gradient at \\y\\ and \\b=X^\top g\\ is the
gradient at \\w\\.

### dtransforms

\\ \dot w = \dot Yz+Y\dot z,\qquad \dot y = \dot Xw+X\dot w. \\

### update_dgrad

\\ \begin{aligned} \dot b &= \dot X^\top g+X^\top\dot g,\\ \dot B_X &=
\dot g w^\top+g\dot w^\top,\\ \dot B_Y &= \dot b z^\top+b\dot z^\top,\\
\dot b_z &= \dot Y^\top b+Y^\top\dot b. \end{aligned} \\

### jacobian

\\ J = \begin{bmatrix} w^\top\otimes I_p & z^\top\otimes X & XY
\end{bmatrix}. \\

Both matrices are stacked by columns, with inputs in the order
\\X,Y,z\\. `outcomes` exposes this matrix.

Implementation in `src/transformations/XYz.h`.
