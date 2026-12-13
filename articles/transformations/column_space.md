# 

# Linear predictors in a column space

Let \\X\\ be a fixed \\n\times p\\ design matrix and \\B\\ a \\p\times
q\\ coefficient matrix.

### transform

\\ Y = XB. \\

Each column of the \\n\times q\\ matrix \\Y\\ contains predictions for
one response.

### update_grad

\\ B\_{\mathrm{in}} = X^\top G. \\

For an incoming \\n\times q\\ gradient \\G\\, add \\B\_{\mathrm{in}}\\
to the coefficient gradient.

### dtransforms

\\ \dot Y = X\dot B. \\

### update_dgrad

\\ \dot B\_{\mathrm{in}} = X^\top\dot G. \\

The design matrix is fixed, so the directional gradient depends only on
the change in \\G\\.

### jacobian

\\ J = I_q\otimes X. \\

Stacking the columns of \\B\\ gives one block of \\X\\ per response in
this Jacobian. `outcomes` returns the matrix.

### dconstraints

Let the columns \\n_k\\ of \\N\\ form an orthonormal basis for the null
space of \\X^\top\\. Then \\N^\top Y=0\\. Each basis column and response
gives one linear constraint,

\\ \begin{aligned} c\_{kj}(Y) &= n_k^\top Y\_{\cdot j}=0,\\ \nabla_Y
c\_{kj} &= n_k e_j^\top,\\ \nabla^2\_{\operatorname{vec}(Y)} c\_{kj} &=
0. \end{aligned} \\

Here \\e_j\\ selects response \\j\\. When \\X\\ spans all of \\\mathbb
R^n\\, there are no such constraints.

Implementation in `src/transformations/column_space.h`.
