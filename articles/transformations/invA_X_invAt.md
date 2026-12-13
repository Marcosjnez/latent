# 

# Propagating a covariance through structural paths

Let \\B\\ and \\X\\ be square matrices of the same size, \\A=I-B\\, and
\\Q=A^{-1}\\. In a covariance model, \\X\\ describes disturbances and
\\Q\\ propagates them through structural paths.

### transform

\\ S = QXQ^\top. \\

The implementation computes this expression by solving linear systems
with \\A\\.

### update_grad

\\ \begin{aligned} T &= GS^\top+G^\top S,\\ B_B &= Q^\top T,\\ B_X &=
Q^\top GQ. \end{aligned} \\

Here \\G\\ is the incoming matrix gradient at \\S\\. Add \\B_B\\ and
\\B_X\\ to the gradients of \\B\\ and \\X\\. The reverse routines divide
the gradient of a repeated output index equally among its occurrences
and accumulate repeated input contributions.

### dtransforms

\\ \begin{aligned} K &= Q\dot B,\qquad \dot Q = KQ,\\ \dot S &=
KS+SK^\top+Q\dot XQ^\top. \end{aligned} \\

### update_dgrad

\\ \begin{aligned} \dot T &= \dot G S^\top+G\dot S^\top+\dot G^\top
S+G^\top\dot S,\\ \dot B_B &= \dot Q^\top T+Q^\top\dot T,\\ \dot B_X &=
\dot Q^\top GQ+Q^\top\dot G Q+Q^\top G\dot Q. \end{aligned} \\

### jacobian

\\ \begin{aligned} \frac{\partial\operatorname{vec}(S)}{\partial
B\_{ij}} &= \operatorname{vec}(QE\_{ij}S+SE\_{ij}^\top Q^\top),\\
\frac{\partial\operatorname{vec}(S)}{\partial X\_{ij}} &=
\operatorname{vec}(QE\_{ij}Q^\top). \end{aligned} \\

Here \\E\_{ij}=e_i e_j^\top\\ puts a unit in position \\(i,j)\\. The
\\B\\ block precedes the \\X\\ block, and each uses column-major order.
`outcomes` exposes the matrix.

### Reusing the factorization

`evaluate` factorizes the finite, nonsingular \\A\\ as \\PA=LU\\.
`solve_A` solves with \\L,U\\ and the permutation \\P\\, for several
right-hand sides at once. In ordinary mode it applies \\Q\\ and in
transpose mode it applies \\Q^\top\\. `sandwich` applies the chosen
solve twice, transposing between applications. For a matrix \\M\\ its
two modes give

\\ \begin{aligned} \text{Ordinary} &\quad QMQ^\top,\\ \text{Transpose}
&\quad Q^\top MQ. \end{aligned} \\

These are exactly the operations needed for the covariance value and its
reverse derivative.

Implementation in `src/transformations/invA_X_invAt.h`.
