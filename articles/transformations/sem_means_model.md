# 

# Model-implied means in a factor model

Let $`\nu`$ contain $`p`$ observed intercepts, let $`\Lambda`$ be the
$`p\times q`$ loading matrix and let $`\alpha`$ contain $`q`$ latent
means. `transform` gives the observed means $`m=\nu+\Lambda\alpha`$.

### Direction and gradient

Each input can change. `dtransform` computes
``` math
\dot m=\dot\nu+\dot\Lambda\alpha+\Lambda\dot\alpha.
```
For an incoming gradient $`g`$ at $`m`$, `update_grad` adds
``` math
b_\nu=g,\qquad B_\Lambda=g\alpha^\top,\qquad b_\alpha=\Lambda^\top g.
```
`update_dgrad` adds
``` math
\dot b_\nu=\dot g,\quad \dot B_\Lambda=\dot g\alpha^\top+g\dot\alpha^\top,\quad
\dot b_\alpha=\dot\Lambda^\top g+\Lambda^\top\dot g.
```

### Jacobian

With column-major coordinates for the loading matrix, `jacobian` returns
$`[\,I_p\quad\alpha^\top\otimes I_p\quad\Lambda\,]`$. `outcomes` exposes
the fitted `meanshat` and the Jacobian.

Implementation in `src/transformations/sem_means_model.h`.
