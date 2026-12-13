# 

# Model-implied means in a factor model

Let \\\nu\\ contain \\p\\ observed intercepts, let \\\Lambda\\ be the
\\p\times q\\ loading matrix and let \\\alpha\\ contain \\q\\ latent
means.

### transform

\\ m = \nu+\Lambda\alpha. \\

The observed means combine the intercepts with the contribution from the
latent means.

### update_grad

\\ \begin{aligned} b\_\nu &= g,\\ B\_\Lambda &= g\alpha^\top,\\
b\_\alpha &= \Lambda^\top g. \end{aligned} \\

The incoming gradient \\g\\ at \\m\\ contributes to the gradients of the
intercepts, loadings and latent means.

### dtransforms

\\ \dot m = \dot\nu+\dot\Lambda\alpha+\Lambda\dot\alpha. \\

### update_dgrad

\\ \begin{aligned} \dot b\_\nu &= \dot g,\\ \dot B\_\Lambda &= \dot
g\alpha^\top+g\dot\alpha^\top,\\ \dot b\_\alpha &= \dot\Lambda^\top
g+\Lambda^\top\dot g. \end{aligned} \\

### jacobian

\\ J = \begin{bmatrix} I_p & \alpha^\top\otimes I_p & \Lambda
\end{bmatrix}. \\

The loading matrix uses column-major coordinates. `outcomes` exposes the
fitted `meanshat` and the Jacobian.

Implementation in `src/transformations/sem_means_model.h`.
