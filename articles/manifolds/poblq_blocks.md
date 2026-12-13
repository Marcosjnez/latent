# 

# Oblique blocks with perpendicular subspaces

A square \\p\times p\\ matrix \\X\\ is partitioned into groups of
unit-length columns. Columns in the same oblique group may correlate.
Different groups are perpendicular. Unlisted columns form a final
orthonormal group. For example, an oblique group containing factors 1
and 3 permits their correlation while requiring each to be perpendicular
to all remaining factors.

`check_poblq_blocks_oblique` reads block sizes or disjoint lists of
one-based factor positions. `choose_poblq_blocks` orders columns
internally by block and `poblq_blocks_constraints` builds the Gram
constraint mask. The optimizer keeps the original parameter indexing.

### param

Let \\S\\ select the block in internal column order from the vector of
\\n\\ free parameters \\\theta\\. Write \\X_i\\ for the columns in group
\\i\\. The method caches the eigensystems of the oblique Gram matrices.

\\ \begin{aligned} \operatorname{vec}(X)&=S\theta, \\ K_i&=X_i^\top
X_i=V_i\operatorname{diag}(\lambda_i)V_i^\top. \end{aligned} \\

For the orthonormal group \\o\\, \\K_o=I\\ at a feasible point.

### normal_coefficients

Given an ambient matrix \\Z\\, construct the symmetric block matrix
\\A=A(Z)\\. For an oblique group \\i\\, \\D\\ keeps only the diagonal.
The orthonormal group uses the full symmetric part.

\\ \begin{aligned} A\_{ii}&=D(X_i^\top Z_i), \\
A\_{oo}&=\tfrac12(X_o^\top Z_o+Z_o^\top X_o). \end{aligned} \\

For two different groups, the off-diagonal blocks solve a Sylvester
equation.

\\ \begin{aligned} C\_{ij}&=X_i^\top Z_j+Z_i^\top X_j, \\
K_iA\_{ij}+A\_{ij}K_j&=C\_{ij}, \\ A\_{ji}&=A\_{ij}^\top. \end{aligned}
\\

### solve_blocks_sylvester

For two oblique groups, divide each entry of the transformed right-hand
side by the sum of its two eigenvalues.

\\ \begin{aligned} W\_{ab}&=\frac{(V_i^\top C\_{ij}V_j)\_{ab}}
{\lambda\_{ia}+\lambda\_{jb}}, \\ A\_{ij}&=V_i W V_j^\top. \end{aligned}
\\

When one group is orthonormal, its eigenvalues are all one and the
calculation simplifies accordingly.

### project

The normal component is \\XA(Z)\\. Subtracting it leaves a tangent
matrix.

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

`poblq_blocks_retract` builds the groups in order from the trial matrix
\\Y=X+U\\. Start with \\P=0\\, the projector onto the previously
accepted groups. For each oblique group project the trial columns,
normalize each column and update \\P\\.

\\ \begin{aligned} Z_i&=(I-P)Y_i, \\ (R_i)\_j&=\frac{(Z_i)\_j}{\lVert
(Z_i)\_j\rVert_2}, \\ P&\leftarrow P+R_i(R_i^\top R_i)^{-1}R_i^\top.
\end{aligned} \\

For the final orthonormal group, if present, use the polar factor.

\\ Z_o=(I-P)Y_o,\qquad R_o=Z_o(Z_o^\top Z_o)^{-1/2}. \\

Each projected block must have full column rank. The method writes the
retracted matrix into the block’s coordinates.

### tangent_basis

The inherited [basis
routine](https://marcosjnez.github.io/latent/articles/manifolds/poblq.html#tangent_basis)
finds an orthonormal basis \\B\\ for the null space of the constraint
derivatives. If the oblique groups have sizes \\b_i\\, the number of
independent constraints \\r\\ and tangent directions \\d\\ are

\\ r=\frac{p(p+1)}2-\sum_i\frac{b_i(b_i-1)}2, \qquad d=p^2-r. \\

### dconstraints

The inherited method records the required entries of \\C(X)\\ and their
first and second derivatives.

\\ \begin{aligned} C(X)&=X^\top X-I_p, \\ DC(X)\[U\]&=X^\top U+U^\top X,
\\ D^2C(X)\[U,V\]&=U^\top V+V^\top U. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The selection matrix restores the original column order and puts zeros
outside the block.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times d}. \\

Source files `src/manifolds/poblq_blocks.h` and `src/manifolds/poblq.h`.
