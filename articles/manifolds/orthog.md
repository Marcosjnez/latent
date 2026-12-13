# 

# Perpendicular columns with free lengths

This manifold represents a \\p\times q\\ matrix \\X\\ with mutually
perpendicular, nonzero columns, where \\p\ge q\\. Their lengths are
parameters. Thus \\X^\top X\\ is diagonal and its diagonal entries can
vary.

### param

`choose_orthog` supplies the shape and coordinate indices. Let \\S\\
select the block from the vector of \\n\\ free parameters \\\theta\\.
The method reads \\X\\ in column order. Write \\n_j\\ for the length of
column \\j\\.

\\ \operatorname{vec}(X)=S\theta,\qquad n_j=\lVert x_j\rVert_2. \\

A tangent direction \\U\\ makes all off-diagonal entries of \\X^\top
U+U^\top X\\ vanish.

### normal_coefficients

To remove the normal component from a matrix \\Z\\, form the symmetric
matrix \\A(Z)\\ with zero diagonal and

\\ A(Z)\_{ij}=\frac{(X^\top Z+Z^\top X)\_{ij}} {n_i^2+n_j^2},\qquad i\ne
j. \\

### project

The normal component is \\XA(Z)\\. Subtracting it leaves a tangent
matrix.

\\ P_X(Z)=Z-XA(Z). \\

### proj

For the ambient gradient \\G\\, the manifold gradient is

\\ \operatorname{grad} f(X)=P_X(G). \\

### hess

The Hessian corrects the change in \\G\\ along \\U\\ before projecting
it onto the tangent space.

\\ \begin{aligned} \dot G&=DG(X)\[U\], \\ \operatorname{Hess}
f(X)\[U\]&=P_X\bigl(\dot G-UA(G)\bigr). \end{aligned} \\

### retr

For a full-rank trial matrix \\Y=X+U\\, `retract` takes a thin QR
decomposition with positive diagonal in \\R\\. The retraction retains
the **trial** column lengths.

\\ \begin{aligned} Y &= QR, \\ R_X(U)&=Q\operatorname{diag}(\lVert
y_1\rVert_2,\ldots,\lVert y_q\rVert_2). \end{aligned} \\

### tangent_basis

Write \\q_j=x_j/n_j\\. The local basis \\B\\ includes a length change
along \\q_j\\ in each column. Each pair \\i\<j\\ also contributes a
rotation. With \\e_j\\ denoting a coordinate vector, the corresponding
matrices are

\\ \begin{aligned} U_j&=q_j e_j^\top, \\ U\_{ij}&=\frac{n_i q_j
e_i^\top-n_j q_i e_j^\top} {\sqrt{n_i^2+n_j^2}}. \end{aligned} \\

An orthonormal basis for the complement of the column space supplies a
further \\p-q\\ directions per column. Vectorizing all directions gives
\\d=pq-q(q-1)/2\\ orthonormal columns.

### dconstraints

Each pair \\i\<j\\ gives one constraint. Its derivatives use columns
\\u_i,u_j\\ of \\U\\ and \\v_i,v_j\\ of \\V\\.

\\ \begin{aligned} c\_{ij}(X)&=x_i^\top x_j, \\
Dc\_{ij}(X)\[U\]&=x_i^\top u_j+u_i^\top x_j, \\ D^2
c\_{ij}(X)\[U,V\]&=u_i^\top v_j+v_i^\top u_j. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times d}. \\

Source file `src/manifolds/orthog.h`.
