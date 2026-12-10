# 

# Exponential

`transform` computes $`y=\exp(x)`$ entry by entry. This represents a
positive parameter on an unconstrained log scale. At $`x_i=0`$, the
transformed parameter and its local slope both equal one.

### Direction and Jacobian

A change $`\dot x`$ gives the `dtransform` result
$`\dot y=y\odot\dot x`$, where $`\odot`$ denotes entrywise
multiplication. Thus `jacobian` returns $`J=\operatorname{Diag}(y)`$.

### Gradient and directional gradient

If $`g`$ is the incoming gradient at $`y`$, `update_grad` adds
$`y\odot g`$ to the input gradient. For an incoming directional change
$`\dot g`$, `update_dgrad` adds
``` math
y\odot\dot g+\dot y\odot g
=y\odot(\dot g+\dot x\odot g).
```
The second term reflects the curvature of the exponential. `outcomes`
exposes the Jacobian. The implementation uses Armadillo’s truncated
exponential and reuses the computed value as its slope. The smooth
formulas apply within the exponential’s numerical range.

Implementation in `src/transformations/exponential.h`.
