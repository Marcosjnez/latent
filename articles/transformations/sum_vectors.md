# 

# Sum of vectors

Let $`x_1,\ldots,x_m`$ be vectors of length $`p`$. `transform` adds
them, $`y=\sum_{j=1}^m x_j`$. For directions $`\dot x_j`$, `dtransform`
gives $`\dot y=\sum_j\dot x_j`$.

An incoming output gradient $`g`$ reaches every summand. `update_grad`
adds $`g`$ to each input gradient, and `update_dgrad` adds $`\dot g`$ to
each input directional gradient. The derivative is constant.

In stacked input coordinates, `jacobian` forms the $`p\times mp`$ block
row $`[\,I_p\ \cdots\ I_p\,]`$. The `outcomes` method exposes this
matrix as `jacobian`.

Implementation in `src/transformations/sum_vectors.h`.
