# 

# Solving a structural equation for a vector

Let \\A=I-B\\. The matrix \\B\\ contains structural coefficients and
\\v\\ is a vector of direct inputs.

### transform

\\ Ay=v,\qquad y=A^{-1}v. \\

The implementation reuses a factorization of \\A\\ for subsequent
solves.

### update_grad

\\ \begin{aligned} A^\top u &= g,\\ B_B &= u y^\top,\qquad b_v = u.
\end{aligned} \\

Solve for \\u\\ using the incoming gradient \\g\\ at \\y\\. Add \\B_B\\
to the gradient of \\B\\ and \\b_v\\ to the gradient of \\v\\. An output
index repeated \\m\\ times receives \\1/m\\ of its shared incoming
gradient at each occurrence. Contributions at repeated input indices are
added.

### dtransforms

\\ A\dot y = \dot v+\dot B y. \\

Differentiating the linear system avoids forming an inverse.

### update_dgrad

\\ \begin{aligned} A^\top\dot u &= \dot g+\dot B^\top u,\\ \dot B_B &=
\dot u y^\top+u\dot y^\top,\\ \dot b_v &= \dot u. \end{aligned} \\

### jacobian

\\ J = \begin{bmatrix}y^\top\otimes A^{-1} & A^{-1}\end{bmatrix}. \\

The columns correspond to \\B\\ in column-major order followed by \\v\\.
`outcomes` exposes this Jacobian.

### Reusing the factorization

`evaluate` forms a pivoted LU factorization \\PA=LU\\ of the finite,
nonsingular matrix \\A\\. For a right-hand side \\r\\, `solve_A`
computes \\z\\ by successive triangular solves,

\\ \begin{aligned} Az=r &\implies Lt=Pr,\quad Uz=t,\\ A^\top z=r
&\implies U^\top t=r,\quad L^\top b=t,\\ &\phantom{\implies} z=P^\top b.
\end{aligned} \\

Updating the value refreshes these factors. Requesting the local
Jacobian refreshes them and solves with unit vectors to obtain the
columns of \\A^{-1}\\.

Implementation in `src/transformations/invAx.h`.
