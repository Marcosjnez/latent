# 

# Orthonormal matrix columns

Let \\X\\ have \\p\\ rows and \\q\\ orthonormal columns, with \\p\ge
q\\. Its Gram matrix satisfies \\X^\top X=I_q\\. This is the Stiefel
manifold with the ambient Frobenius inner product.

### param

`choose_orth` supplies the indices and dimensions. Let \\S\\ select the
block from the vector of \\n\\ free parameters \\\theta\\. Reading these
coordinates in column order gives \\X\\. Differentiating the defining
equality gives the condition for a tangent matrix \\U\\.

\\ \begin{aligned} \operatorname{vec}(X)&=S\theta, \\ X^\top U+U^\top
X&=0. \end{aligned} \\

### proj

Write \\\operatorname{sym}(M)=(M+M^\top)/2\\. The orthogonal projection
removes the normal component of the ambient gradient \\G\\.

\\ \begin{aligned} P_X(Z)&= Z-X\operatorname{sym}(X^\top Z), \\
\operatorname{grad} f(X)&=P_X(G). \end{aligned} \\

### hess

The correction inside the projection accounts for the rotation of the
tangent space along \\U\\.

\\ \begin{aligned} \dot G&=DG(X)\[U\], \\ A&=\operatorname{sym}(X^\top
G), \\ \operatorname{Hess} f(X)\[U\]&=P_X(\dot G-UA). \end{aligned} \\

### retr

For a full-column-rank trial matrix \\Y=X+U\\, `retract` takes a thin QR
factorization. It chooses the signs so that the diagonal of \\R\\ is
positive.

\\ Y=QR,\qquad R\_{jj}\>0,\qquad R_X(U)=Q. \\

The optimizer stores \\Q\\ in the selected coordinates. `orth` applies
the same operation to a supplied matrix. `rorth` applies it to a matrix
of independent standard normal entries.

### tangent_basis

Let \\X\_\perp\\ be an orthonormal basis for the complement of the
column space. A tangent direction has the form

\\ U=X\Omega+X\_\perp K,\qquad \Omega^\top=-\Omega. \\

For \\\Omega\\, take one normalized skew-symmetric coordinate
\\(E\_{ij}-E\_{ji})/\sqrt{2}\\ at a time, with \\i\<j\\. For \\K\\, take
one matrix unit at a time. Vectorizing the resulting directions gives
the columns of the local basis \\B\\. Its dimension is

\\ d=\frac{q(q-1)}{2}+(p-q)q=pq-\frac{q(q+1)}{2}. \\

### dconstraints

The method records one copy of each entry on or below the diagonal of
\\C(X)\\ and the same entries of its derivatives.

\\ \begin{aligned} C(X)&=X^\top X-I_q, \\ DC(X)\[U\]&=X^\top U+U^\top X,
\\ D^2C(X)\[U,V\]&=U^\top V+V^\top U. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times d}. \\

Source file `src/manifolds/orth.h`.
