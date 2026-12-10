# 

# Univariate Gaussian log densities

The transformation adds conditionally independent Gaussian indicator
contributions to a running case-by-class log-density matrix $`L_0`$. For
case $`i`$, indicator $`j`$, and class $`k`$, use the mean $`\mu_{jk}`$
and variance $`v_{jk}`$. Let $`r=y_{ij}-\mu_{jk}`$ and, for one observed
response, set
``` math
\ell=-\tfrac12\{\log(2\pi)+\log v+r^2/v\}.
```
`transform` gives $`L_{ik}=(L_0)_{ik}+\sum_{j\text{ observed}}\ell`$.
The implementation floors small variances at machine epsilon. The
derivative formulas use the resulting variance and omit the derivative
of the clipping operation.

### Scores and forward direction

For an observed response, the mean and variance scores are
``` math
a=\frac{r}{v},\qquad b=\frac{r^2-v}{2v^2}.
```
`dtransform` adds $`\sum_j(a\dot\mu_{jk}+b\dot v_{jk})`$ to
$`(\dot L_0)_{ik}`$, over observed indicators. `jacobian` places the
same scores into the corresponding parameter columns of row $`(i,k)`$,
with an identity block for $`L_0`$. `outcomes` exposes this Jacobian.

### Sending the gradient back

For an incoming gradient $`G`$ at $`L`$, `update_grad` adds
$`\sum_i G_{ik}(a,b)`$ to each pair of input gradients
$`(\mu_{jk},v_{jk})`$, skipping missing observations. The derivative
with respect to the running log density is the identity. Its incoming
gradient already occupies the accumulator coordinates in the package
pipeline.

The score changes in `update_dgrad` are
``` math
\dot a=-\dot\mu/v-r\dot v/v^2,\qquad
\dot b=-r\dot\mu/v^2+(v/2-r^2)\dot v/v^3.
```
The contribution to $`(\mu_{jk},v_{jk})`$ is
$`\sum_i\{\dot G_{ik}(a,b)+G_{ik}(\dot a,\dot b)\}`$.

Implementation in `src/transformations/normal.h`.
