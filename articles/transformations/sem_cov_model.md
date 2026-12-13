# 

# Model-implied covariance in a factor model

Let \\\Lambda\\ be the \\p\times q\\ loading matrix, \\\Phi\\ the latent
covariance and \\\Theta\\ the residual covariance.

### transform

\\ S = \Lambda\Phi\Lambda^\top+\Theta. \\

The first term represents covariance explained by the factors.
Structural regressions can enter upstream through the latent covariance
supplied to this transformation.

### update_grad

\\ \begin{aligned} B\_\Lambda &= G\Lambda\Phi^\top+G^\top\Lambda\Phi,\\
B\_\Phi &= \Lambda^\top G\Lambda,\\ B\_\Theta &= G. \end{aligned} \\

These are the contributions from the incoming matrix gradient \\G\\ at
\\S\\. If multiple output entries share storage, the earlier copies
receive zero in \\G\\ and \\\dot G\\. This matters for symmetric
covariance matrices.

### dtransforms

\\ \begin{aligned} \dot S &=
\dot\Lambda\Phi\Lambda^\top+\Lambda\dot\Phi\Lambda^\top\\ &\quad
+\Lambda\Phi\dot\Lambda^\top+\dot\Theta. \end{aligned} \\

### update_dgrad

Put \\U=\Lambda\Phi^\top\\ and \\V=\Lambda\Phi\\. Applying the product
rule gives

\\ \begin{aligned} \dot U &=
\dot\Lambda\Phi^\top+\Lambda\dot\Phi^\top,\\ \dot V &=
\dot\Lambda\Phi+\Lambda\dot\Phi,\\ \dot B\_\Lambda &= \dot G U+G\dot
U+\dot G^\top V+G^\top\dot V,\\ \dot B\_\Phi &= \dot\Lambda^\top
G\Lambda+ \Lambda^\top\dot G\Lambda+\Lambda^\top G\dot\Lambda,\\ \dot
B\_\Theta &= \dot G. \end{aligned} \\

### jacobian

\\ \begin{aligned} J\_\Lambda &= U\otimes I_p+(I_p\otimes V)K,\\ J\_\Phi
&= \Lambda\otimes\Lambda,\\ J\_\Theta &= I\_{p^2}. \end{aligned} \\

Here \\K\\ transposes a vectorized \\p\times q\\ matrix, so
\\K\operatorname{vec}(\Lambda)=\operatorname{vec}(\Lambda^\top)\\.
`outcomes` exposes the horizontal concatenation of the three blocks in
column-major coordinates for \\(\Lambda,\Phi,\Theta)\\.

Implementation in `src/transformations/sem_cov_model.h`.
