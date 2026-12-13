# 

# Unit-length matrix columns

The oblique manifold contains \\p\times q\\ matrices
\\X=\[x_1,\ldots,x_q\]\\ with \\x_j^\top x_j=1\\ for every column. Two
distinct columns can have any inner product allowed by their lengths.
For instance, their inner product can represent a correlation.

### param

`choose_oblq` specifies the coordinates and shape. Let \\S\\ select the
entries of this block from the vector of \\n\\ free parameters
\\\theta\\. The method reads the matrix in column order. For a square
matrix \\M\\, let \\D(M)\\ retain its diagonal and set its other entries
to zero.

\\ \operatorname{vec}(X)=S\theta,\qquad D(X^\top X)=I_q. \\

### proj

A tangent matrix \\U\\ satisfies \\D(X^\top U)=0\\. Under the Frobenius
inner product \\\operatorname{tr}(U^\top V)\\, the projection removes
the radial component from each column of the ambient gradient \\G\\.

\\ \begin{aligned} P_X(Z)&=Z-XD(X^\top Z), \\ \operatorname{grad}
f(X)&=P_X(G). \end{aligned} \\

### hess

The Hessian applies the [sphere
correction](https://marcosjnez.github.io/latent/articles/manifolds/unit.html#hess)
independently to each column.

\\ \begin{aligned} \dot G&=DG(X)\[U\], \\ \operatorname{Hess}
f(X)\[U\]&=P_X(\dot G)-U D(X^\top G). \end{aligned} \\

### retr

For the trial matrix \\Y=X+U\\, the retraction divides each nonzero
column by its length.

\\ \[R_X(U)\]\_j=\frac{y_j}{\lVert y_j\rVert_2}. \\

The standalone `oblq` routine uses the same normalization, and `roblq`
starts from independent standard normal entries.

### tangent_basis

Let \\B_j\\ be the Householder basis for \\x_j^\perp\\. Placing these
bases in separate column blocks gives \\q(p-1)\\ orthonormal directions
in vectorized coordinates.

\\ B=\operatorname{blockdiag}(B_1,\ldots,B_q). \\

### dconstraints

There is one equality per column. For matrix directions \\U,V\\ with
columns \\u_j,v_j\\,

\\ \begin{aligned} c_j(X)&=x_j^\top x_j-1, \\ Dc_j(X)\[U\]&=2x_j^\top
u_j, \\ D^2 c_j(X)\[U,V\]&=2u_j^\top v_j. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times q(p-1)}. \\

Source file `src/manifolds/oblq.h`.
