# 

# Categorical indicator log probabilities

For indicator $`j`$, let $`P_j`$ have response categories in rows and
classes in columns. Let $`M_j`$ be the case-by-category indicator matrix
for the observed responses. A missing response has a row of zeros. The
following matrix equations express the implementation’s direct lookups
by observed category.

### Value and direction

With running case-by-class log densities $`L_0`$, `transform` gives
``` math
L=L_0+\sum_j M_j\log P_j.
```
Logarithms and divisions here act entry by entry. Each observed item
adds the log probability of its response category in each class. For
positive probabilities `dtransform` gives
``` math
\dot L=\dot L_0+\sum_j M_j(\dot P_j/P_j).
```
The value routine uses a truncated logarithm. The derivative routines
use reciprocals of the probabilities.

### Gradient and Jacobian

For the incoming gradient $`G`$ at $`L`$, `update_grad` adds
$`B_j=(M_j^\top G)/P_j`$ to the gradient of $`P_j`$. `update_dgrad` adds
``` math
\dot B_j=(M_j^\top\dot G)/P_j-(M_j^\top G)\odot\dot P_j/P_j^2.
```
The running log density has the identity derivative. The incoming
gradient remains on the shared accumulator coordinates.

The block of `jacobian` for $`\operatorname{vec}(P_j)`$ is
``` math
(I_K\otimes M_j)\operatorname{Diag}(1/\operatorname{vec}(P_j)),
```
where $`K`$ is the number of classes. The blocks follow item order and
are followed by the identity for $`L_0`$. `outcomes` exposes the matrix.

Implementation in `src/transformations/multinomial.h`.
