# 

# Standardizing response slopes

The rows of \\B\\ contain slopes for different responses and the columns
refer to predictors. Let \\v\\ be the positive conditional response
variances and \\D=\operatorname{Diag}(v^{-1/2})\\. Powers and divisions
of vectors here act entry by entry.

### transform

\\ S = DB. \\

Each row is expressed per conditional response standard deviation.

### update_grad

\\ \begin{aligned} u &= (G\odot S)\mathbf{1},\\ B_B &= DG,\qquad b_v =
-\frac{u}{2v}. \end{aligned} \\

Here \\u\\ contains the row sums of the elementwise products of the
incoming gradient \\G\\ and the standardized slopes. Add \\B_B\\ to the
slope gradient and \\b_v\\ to the variance gradient.

### dtransforms

Let \\t=\dot v/v\\ and \\T=\operatorname{Diag}(t)\\. Then

\\ \begin{aligned} \dot D &= -\tfrac12 DT,\\ \dot S &= D\dot B-\tfrac12
TS. \end{aligned} \\

### update_dgrad

\\ \begin{aligned} \dot u &= (\dot G\odot S+G\odot\dot S)\mathbf{1},\\
\dot B_B &= \dot D G+D\dot G,\\ \dot b_v &= -\frac{\dot u-u\odot t}{2v}.
\end{aligned} \\

### jacobian

\\ \frac{\partial S\_{ij}}{\partial B\_{ij}} = \frac{1}{\sqrt{v_i}},
\qquad \frac{\partial S\_{ij}}{\partial v_i} = -\frac{S\_{ij}}{2v_i}. \\

All other entries in this row vanish. The slopes precede the variances
and use column-major order. `outcomes` exposes the Jacobian.

Implementation in `src/transformations/standardize_slopes.h`.
