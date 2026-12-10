# 

# The unregistered dbeta header

This header contains an unfinished class named `beta`. The
transformation factory does not register it. The expression in the file
is a Gaussian log density with a standard-deviation parameter. The name
of the file can therefore be misleading when reading the source.

### Value and reverse derivative in the draft

For case $`i`$, indicator $`j`$ and class $`k`$ let
$`r=y_{ij}-\mu_{jk}`$, and write $`\sigma=\sigma_{jk}>0`$. `transform`
constructs one contribution per observed combination,
``` math
\ell_{ijk}=-\tfrac12 r^2/\sigma^2-\log\sigma-\tfrac12\log(2\pi).
```
The draft initializes missing contributions to zero. For an incoming
gradient $`G`$ over this array, `update_grad` sums over observed cases
and adds
``` math
\sum_i G_{ijk}\frac{r}{\sigma^2}
\quad\text{and}\quad
\sum_i G_{ijk}\frac{r^2-\sigma^2}{\sigma^3}
```
to the gradients of $`\mu_{jk}`$ and $`\sigma_{jk}`$, respectively.

### Remaining methods

`dtransform`, `update_dgrad` and `jacobian` have empty bodies. The
mathematical Jacobian row of the expression would contain the two scores
above before weighting by $`G_{ijk}`$, but this header does not
construct it. Its `outcomes` routine also refers to unfinished
constraint quantities. The active univariate Gaussian transformation is
described in the `normal` vignette.

Implementation in `src/transformations/dbeta.h`.
