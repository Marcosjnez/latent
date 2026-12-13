# 

# Probabilities on the simplex

An interior probability vector \\p\\ has positive entries and \\\mathbf
1^\top p=1\\. A tangent vector \\u\\ redistributes probability, so
\\\mathbf 1^\top u=0\\. A vector such as \\(0.02,-0.02,0)^\top\\
transfers two percentage points between categories.

### param

`choose_simplex` selects the \\m\\ probabilities. Let \\S\\ select these
entries from the vector of \\n\\ free parameters \\\theta\\. The metric
weights displacements by inverse probability.

\\ \begin{aligned} p &= S\theta, \\ \langle u,v\rangle_p &=
u^\top\operatorname{diag}(1/p)\\v. \end{aligned} \\

### proj

Let \\g\\ be the ordinary coordinate gradient. The tangent vector
representing the differential under this metric is

\\ \operatorname{grad} f(p)
=\bigl(\operatorname{diag}(p)-pp^\top\bigr)g. \\

### hess

For a tangent direction \\u\\ write \\\dot g=Dg(p)\[u\]\\. With
\\\odot\\ denoting entrywise multiplication, the covariant derivative of
the simplex gradient is

\\ \begin{aligned} \operatorname{Hess} f(p)\[u\] &=p\odot\dot g+\tfrac12
u\odot g \\ &\quad -p\bigl(p^\top\dot g+\tfrac12 u^\top g\bigr) \\
&\quad -\tfrac12(p^\top g)u. \end{aligned} \\

Its entries sum to zero, so it again describes a redistribution of
probability.

### retr

The retraction clips entries of the trial vector \\y=p+u\\ below machine
epsilon \\\epsilon\\ and renormalizes.

\\ a_i=\max(y_i,\epsilon),\qquad R_p(u)=\frac{a}{\mathbf 1^\top a}. \\

### tangent_basis

The \\m-1\\ Euclidean-orthonormal contrasts span the zero-sum subspace.
Column \\j\\ has \\j\\ initial ones, followed by \\-j\\ and then zeros,
before normalization.

\\ B\_{ij}=\frac{1}{\sqrt{j(j+1)}} \begin{cases} 1, & i\le j, \\ -j, &
i=j+1, \\ 0, & i\>j+1. \end{cases} \\

### dconstraints

The sum constraint is linear. Its Hessian is zero.

\\ \begin{aligned} c(p)&=\mathbf 1^\top p-1, \\ \nabla c(p)&=\mathbf 1,
\\ \nabla^2 c(p)&=0. \end{aligned} \\

### outcomes

The matrix returned as `tangent_basis` has one row per free parameter.
The rows outside this block are zero.

\\ T = S^\top B, \qquad T\in\mathbb R^{n\times (m-1)}. \\

Source file `src/manifolds/simplex.h`.
