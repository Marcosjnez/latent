# 

# Standardizing response slopes

The rows of $`B`$ contain slopes for different responses and the columns
refer to predictors. Let $`v`$ be the positive conditional response
variances and $`D=\operatorname{Diag}(v^{-1/2})`$. `transform` returns
$`S=DB`$, so each row is expressed per conditional response standard
deviation. Powers and divisions of vectors here act entry by entry.

### Direction and gradient

Let $`t=\dot v/v`$, $`T=\operatorname{Diag}(t)`$, and $`\dot D=-DT/2`$.
`dtransform` computes
``` math
\dot S=D\dot B-TS/2.
```
For an incoming gradient matrix $`G`$, put $`u=(G\odot S)\mathbf1`$, the
row sums of elementwise products. `update_grad` adds
``` math
B_B=DG,\qquad b_v=-u/(2v).
```
`update_dgrad` puts $`\dot u=(\dot G\odot S+G\odot\dot S)\mathbf1`$ and
adds
``` math
\dot B_B=\dot DG+D\dot G,\qquad \dot b_v=-(\dot u-u\odot t)/(2v).
```

### Jacobian

Output slope $`S_{ij}`$ has two local derivatives. With respect to
$`B_{ij}`$ it is $`v_i^{-1/2}`$, and with respect to $`v_i`$ it is
$`-S_{ij}/(2v_i)`$. These specify every row of `jacobian` in
column-major order, with all slope columns preceding the variance
columns. `outcomes` exposes the Jacobian.

Implementation in `src/transformations/standardize_slopes.h`.
