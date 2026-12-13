# 

# Euclidean coordinates

A Euclidean block consists of \\m\\ unrestricted parameters
\\x\in\mathbb R^m\\. For example, a regression coefficient can move in
any real direction. The block uses the ordinary inner product \\u^\top
v\\.

### param

`choose_euclidean` reads the coordinate indices. Let \\S\\ select these
entries from the vector of \\n\\ free parameters \\\theta\\. No
auxiliary matrix is needed.

\\ x=S\theta,\qquad T_x\mathbb R^m=\mathbb R^m. \\

### proj

Every direction is tangent. The manifold gradient is the ordinary
gradient \\g\\ of the loss in these coordinates.

\\ \operatorname{grad} f(x)=g. \\

### hess

The Hessian applied to a direction \\u\\ is the change in the gradient
along \\u\\.

\\ \operatorname{Hess} f(x)\[u\]=\dot g=Dg(x)\[u\]. \\

### retr

The optimizer has already added the proposed displacement. The
retraction leaves the trial point in place.

\\ R_x(u)=x+u. \\

### tangent_basis

Each coordinate varies independently. The local basis consists of the
\\m\\ coordinate vectors.

\\ B=I_m. \\

### dconstraints

There are no equality constraints. The constraint Jacobian has zero
rows, so the method appends no derivatives.

\\ Dc(x)\in\mathbb R^{0\times m}. \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
Its columns are the \\m\\ selected columns of \\I_n\\.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times m}. \\

Source file `src/manifolds/euclidean.h`.
