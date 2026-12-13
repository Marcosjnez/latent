# 

# Selected constraints on a Gram matrix

A partially oblique \\p\times q\\ matrix \\X\\ allows the model to
choose which columns must have unit length and which pairs must be
perpendicular. A symmetric mask \\M\\ describes the constraints on the
Gram matrix. A zero on the diagonal fixes the corresponding entry to
one. A zero off the diagonal fixes it to zero. A one leaves the entry
free. For example, unit-length columns 1 and 2 can correlate when
\\M\_{11}=M\_{22}=0\\ and \\M\_{12}=M\_{21}=1\\.

### param

`choose_poblq` validates the mask with `check_poblq_constraints`.
`poblq_constraint_pairs` lists one copy of each constrained pair. Let
\\S\\ select the block from the vector of \\n\\ free parameters
\\\theta\\. Reading these coordinates in column order gives \\X\\ and
its Gram matrix \\K\\.

\\ \operatorname{vec}(X)=S\theta,\qquad K=X^\top X. \\

Write \\\Pi\\ for the operation that keeps only the constrained entries
of a symmetric matrix. At a feasible point, tangent directions \\U\\
satisfy

\\ \Pi(X^\top U+U^\top X)=0. \\

### normal_coefficients

For an ambient matrix \\Z\\, the normal component has the form \\XA\\.
Its coefficient matrix \\A=A(Z)\\ is symmetric and supported on the
constrained entries.

\\ \begin{aligned} W&=X^\top Z+Z^\top X, \\ \Pi(KA+AK)&=\Pi(W), \\
A&=\Pi(A). \end{aligned} \\

### poblq_lyap

`poblq_constraint_basis` builds Frobenius-orthonormal symmetric matrix
units \\B_k\\ on the constrained pairs. For \\i\ne j\\ it places
\\1/\sqrt{2}\\ in both entries of a pair. With \\r\\ constrained pairs,
the restricted system is

\\ \begin{aligned} L\_{k\ell}&=\langle B_k,KB\_\ell+B\_\ell K\rangle_F,
\\ w_k&=\langle B_k,W\rangle_F, \\ La&=w,\qquad A=\sum\_{k=1}^r a_k B_k.
\end{aligned} \\

The code uses a Cholesky solve and checks its residual. With an empty
constraint set, \\A=0\\.

### lyap_sym

The separate helper `lyap_sym` solves the unrestricted equation
\\KA+AK=W\\. For \\K=V\operatorname{diag}(\lambda)V^\top\\, it divides
in the eigenbasis and transforms back.

\\ \widetilde A\_{ij}=\frac{(V^\top W V)\_{ij}}{\lambda_i+\lambda_j},
\qquad A=V\widetilde A V^\top. \\

### project

The masked projection subtracts the normal component obtained from the
restricted system.

\\ P_X(Z)=Z-XA(Z). \\

### proj

The manifold gradient is the projection of the ambient gradient \\G\\.

\\ \operatorname{grad} f(X)=P_X(G). \\

### hess

The Hessian corrects the change in \\G\\ along \\U\\ before projecting
it onto the tangent space.

\\ \begin{aligned} \dot G&=DG(X)\[U\], \\ \operatorname{Hess}
f(X)\[U\]&=P_X\bigl(\dot G-UA(G)\bigr). \end{aligned} \\

### retr

`poblq_retract` visits the columns of the trial matrix \\Y=X+U\\ in
order. For column \\y_j\\, let \\Q_j\\ be an orthonormal basis for the
span of the already retracted columns that must be perpendicular to it.
Normalize the projected column only if its diagonal mask entry is zero.

\\ \begin{aligned} z_j&=(I-Q_jQ_j^\top)y_j, \\ \[R_X(U)\]\_j&=
\begin{cases} z_j/\lVert z_j\rVert_2,& M\_{jj}=0, \\ z_j,& M\_{jj}=1.
\end{cases} \end{aligned} \\

The standalone `poblq` routine uses the same procedure. `rpoblq` applies
it to a random Gaussian matrix.

### tangent_basis

At a regular point the \\r\\ normal directions are linearly independent.
The columns of the local basis \\B\\ form an orthonormal basis for their
orthogonal complement.

\\ \begin{aligned} N &= \bigl\[\operatorname{vec}(XB_k)\bigr\]\_{k=1}^r,
\\ \operatorname{col}(B)&=\ker(N^\top),\qquad d=pq-r. \end{aligned} \\

### dconstraints

The method records the selected entries of \\C(X)\\ and the
corresponding entries of its derivatives.

\\ \begin{aligned} C(X)&=X^\top X-I_q, \\ DC(X)\[U\]&=X^\top U+U^\top X,
\\ D^2C(X)\[U,V\]&=U^\top V+V^\top U. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times d}. \\

Source file `src/manifolds/poblq.h`.
