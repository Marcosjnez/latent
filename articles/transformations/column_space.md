# 

# Linear predictors in a column space

With a fixed $`n\times p`$ design matrix $`X`$ and a $`p\times q`$
coefficient matrix $`B`$, `transform` forms the $`n\times q`$ matrix
$`Y=XB`$. Each column contains predictions for one response.

### Direction and gradient

`dtransform` gives $`\dot Y=X\dot B`$. For an incoming $`n\times q`$
gradient $`G`$, `update_grad` adds $`X^\top G`$ to the coefficient
gradient. `update_dgrad` adds $`X^\top\dot G`$. In column-major
coordinates `jacobian` forms $`I_q\otimes X`$, also returned by
`outcomes`.

### Constraints on the predictions

Let the columns of $`N`$ form an orthonormal basis for the null space of
$`X^\top`$. Then $`N^\top Y=0`$. `dconstraints` supplies one linear
constraint for each basis column and response. Its gradient places that
basis column in the corresponding output block. Every constraint Hessian
is zero. When $`X`$ spans all of $`\mathbb R^n`$, there are no such
constraints.

Implementation in `src/transformations/column_space.h`.
