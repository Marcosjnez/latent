# 

# A vector on the unit sphere

A vector \\x\in\mathbb R^m\\ on the unit sphere satisfies \\x^\top
x=1\\. Suppose \\x\\ is moving with velocity \\u\\. Differentiating the
constraint gives \\x^\top u=0\\. Thus the allowed instantaneous changes
are perpendicular to \\x\\.

### param

`choose_unit` selects the entries of the block. Let \\S\\ select these
coordinates from the vector of \\n\\ free parameters \\\theta\\.

\\ x=S\theta,\qquad T_x\mathbb S^{m-1}=\\u:x^\top u=0\\. \\

### proj

For an ambient gradient \\g\\, the projection removes the component
parallel to \\x\\.

\\ \begin{aligned} P_x(v)&=v-x(x^\top v), \\ \operatorname{grad}
f(x)&=P_x(g). \end{aligned} \\

### hess

The tangent plane changes as \\x\\ moves in the direction \\u\\. This
accounts for the term involving \\x^\top g\\.

\\ \begin{aligned} \dot g&=Dg(x)\[u\], \\ \operatorname{Hess}
f(x)\[u\]&=P_x\bigl(\dot g-(x^\top g)u\bigr). \end{aligned} \\

Even a linear ambient loss can have curvature on the sphere.

### retr

The retraction normalizes the nonzero trial vector \\y=x+u\\.

\\ R_x(u)=\frac{y}{\lVert y\rVert_2}. \\

### tangent_basis

A Householder reflection \\Q\\ takes a coordinate axis \\e_k\\ to
\\x/\lVert x\rVert_2\\. The images of the other \\m-1\\ axes form an
orthonormal basis for \\x^\perp\\.

\\ \begin{aligned} v&=e_k-\frac{x}{\lVert x\rVert_2}, \\
Q&=I_m-2\frac{vv^\top}{v^\top v}, \\ B&=\[Q e_j\]\_{j\ne k}.
\end{aligned} \\

The helper `tangent_complement` chooses \\k\\ at a smallest absolute
entry of \\x\\. For \\m=1\\ the basis has no columns.

### dconstraints

The unit-length constraint and its derivatives are

\\ \begin{aligned} c(x)&=x^\top x-1, \\ Dc(x)\[u\]&=2x^\top u, \\ D^2
c(x)\[u,v\]&=2u^\top v. \end{aligned} \\

The sparse entries are therefore \\2x\\ for the gradient and \\2I_m\\
for the Hessian, placed at the block’s transformed-parameter indices.

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times (m-1)}. \\

Source file `src/manifolds/unit.h`.
