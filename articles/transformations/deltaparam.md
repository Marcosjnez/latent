# 

# Residual variances under delta parameterization

Let \\X\\ be a \\p\times q\\ loading matrix, \\Y\\ a \\q\times q\\
covariance matrix, and \\a\\ a length-\\p\\ input. Write \\v=f(a)\\
entry by entry. Normally \\f(t)=t\\. With `inverse_scale`,
\\f(t)=t^{-2}\\.

### transform

\\ y = v-\operatorname{diag}(XYX^\top). \\

Residual variances are obtained by subtracting explained variances from
the total variances \\v\\.

### update_grad

For an incoming gradient \\g\\, put \\D=\operatorname{Diag}(g)\\ and
\\T=Y+Y^\top\\. The input gradient contributions are

\\ \begin{aligned} b_a &= f'(a)\odot g,\\ B_X &= -DXT,\\ B_Y &= -X^\top
DX. \end{aligned} \\

### dtransforms

\\ \begin{aligned} \dot S &= \dot X YX^\top+X\dot YX^\top+XY\dot
X^\top,\\ \dot y &= f'(a)\odot\dot a-\operatorname{diag}(\dot S).
\end{aligned} \\

### update_dgrad

With \\\dot D=\operatorname{Diag}(\dot g)\\ and \\\dot T=\dot Y+\dot
Y^\top\\, the directional contributions are

\\ \begin{aligned} \dot b_a &= f'(a)\odot\dot g+f''(a)\odot\dot a\odot
g,\\ \dot B_X &= -\dot D XT-D\dot X T-DX\dot T,\\ \dot B_Y &= -\dot
X^\top DX-X^\top\dot D X-X^\top D\dot X. \end{aligned} \\

In the direct variance parameterization \\f'=1,\\ f''=0\\. In the
inverse-scale parameterization \\f'(t)=-2/t^3,\\ f''(t)=6/t^4\\.

### jacobian

\\ \begin{aligned} J_a &= \operatorname{Diag}(f'(a)),\\ \nabla\_{x_i}y_i
&= -Tx_i,\\ \nabla_Y y_i &= -x_i x_i^\top. \end{aligned} \\

Here \\x_i\\ is the transpose of row \\i\\ of \\X\\. Other rows of \\X\\
have zero effect on output \\i\\. Stack the gradients by columns and
transpose them to form the corresponding rows of the Jacobian for
\\(a,\operatorname{vec}X,\operatorname{vec}Y)\\. `outcomes` exposes the
Jacobian.

Implementation in `src/transformations/deltaparam.h`.
