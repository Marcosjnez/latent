# 

# Standardizing a covariance matrix

Let $`S`$ have positive diagonal $`s=\operatorname{diag}(S)`$. The fixed
target variances $`v`$ default to ones, giving correlations. With
$`D=\operatorname{Diag}(\sqrt{v/s})`$, `transform` computes $`R=DSD`$
and sets its diagonal to $`v`$ exactly. Vector division and square roots
here act entry by entry.

### How a change propagates

Let $`t=\dot s/(2s)`$ and $`T=\operatorname{Diag}(t)`$, so
$`\dot D=-TD`$. `dtransform` computes
``` math
\dot R=D\dot S D-TR-RT,\qquad \operatorname{diag}(\dot R)=0.
```
The first term scales the changed covariance itself. The other two terms
account for its two changed standard deviations.

### Sending the gradient back

In the incoming gradient matrices $`G,\dot G`$, set fixed diagonal
entries and earlier occurrences of shared output indices to zero. Write
$`M=G\odot R`$ and $`w=(M+M^\top)\mathbf1`$. `update_grad` adds
``` math
B=DGD-\operatorname{Diag}\{w/(2s)\}.
```

With $`\dot M=\dot G\odot R+G\odot\dot R`$ and
$`\dot w=(\dot M+\dot M^\top)\mathbf1`$, `update_dgrad` adds
``` math
\dot B=\dot DGD+D\dot GD+DG\dot D-
\operatorname{Diag}\{(\dot w-2t\odot w)/(2s)\}.
```

### Jacobian

A diagonal output has a zero Jacobian row. Row $`(i,j)`$, $`i\ne j`$, of
`jacobian` has at most three nonzero entries. The derivative with
respect to $`S_{ij}`$ is $`D_{ii}D_{jj}`$, and the derivatives with
respect to $`S_{ii},S_{jj}`$ are $`-R_{ij}/(2s_i),-R_{ij}/(2s_j)`$.
`outcomes` supplies no additional result.

Implementation in `src/transformations/cov2cor.h`.
