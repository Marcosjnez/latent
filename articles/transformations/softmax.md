# 

# Softmax probabilities

A vector of logits $`x`$ describes one probability distribution. In
`transform`,
``` math
p_i=\frac{\exp(x_i)}{\sum_j\exp(x_j)}.
```
Adding a common constant to every logit leaves the probabilities
unchanged. The value routine uses this property to subtract the largest
logit before exponentiation.

### Direction and gradient

Set $`J=\operatorname{Diag}(p)-pp^\top`$. For a direction $`\dot x`$,
`dtransform` computes
``` math
\dot p=J\dot x=p\odot(\dot x-\mathbf1\,p^\top\dot x).
```
For an incoming gradient $`g`$, `update_grad` adds $`Jg`$ to the input,
using the same weighted-centering formula. Because $`J`$ is symmetric,
this also equals $`J^\top g`$.

`update_dgrad` adds $`J\dot g+\dot Jg`$, where
``` math
\dot J=\operatorname{Diag}(\dot p)-\dot p p^\top-p\dot p^\top.
```
`jacobian` forms $`J`$ explicitly. The directional and reverse routines
use vector products.

### Constraint

The probabilities satisfy $`\mathbf1^\top p=1`$. In output coordinates
`dconstraints` supplies the gradient $`\mathbf1`$ and the zero Hessian.
`outcomes` returns `constraints_deriv` and `jacobian`.

Implementation in `src/transformations/softmax.h`.
