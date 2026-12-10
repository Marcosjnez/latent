# 

# Positive increasing values

To obtain ordered positive values, the transformation first builds
positive increments and then adds them cumulatively. Let $`C`$ be the
lower triangular matrix of ones. `transform` sets $`u=\exp(x)`$ entry by
entry and $`y=Cu`$. For example, $`y_2=e^{x_1}+e^{x_2}`$.

### Direction and gradient

`dtransform` computes $`\dot u=u\odot\dot x`$ and $`\dot y=C\dot u`$. A
change to one increment reaches that position and all later outputs.

For an incoming gradient $`g`$, `update_grad` adds $`u\odot(C^\top g)`$.
The reverse cumulative sum collects all outputs reached by each
increment. `update_dgrad` adds
``` math
\dot u\odot(C^\top g)+u\odot(C^\top\dot g).
```
`jacobian` forms $`C\operatorname{Diag}(u)`$ and `outcomes` exposes it.
The implementation uses a truncated exponential for numerical range.

Implementation in `src/transformations/pos_incrsng.h`.
