# 

# Sparse positive-definite covariance and correlation matrices

A structural zero in a covariance matrix is an orthogonality condition
on two rows of its Cholesky factor. The corresponding factor entry may
be nonzero. This transformation builds a lower triangular factor with
positive diagonal, completes its rows to satisfy the specified zeros,
and optionally fixes row lengths to control variances.

### Building the factor

In `transform` the symmetric binary `target` describes allowed
covariances. Write $`B`$ for the raw lower triangle. Free off-diagonal
entries are unconstrained input coordinates. A free diagonal pivot is
$`B_{ii}=\exp(x_{ii})`$, and an omitted pivot is one. Sweep rows from
top to bottom and columns from left to right. At a required zero
$`(i,j)`$, $`i>j`$, set
``` math
B_{ij}=-\frac{\langle B_{i,<j},B_{j,<j}\rangle}{B_{jj}}.
```
Here $`B_{i,<j}`$ contains row $`i`$ up to column $`j-1`$. This solves
the condition that rows $`i`$ and $`j`$ have zero inner product.

For example, with three variables and only covariance $`(3,2)`$ fixed at
zero, unit raw pivots give
``` math
B=\begin{pmatrix}1&0&0\\a&1&0\\b&-ab&1\end{pmatrix}.
```
The second and third rows have inner product $`ab-ab=0`$ for every
$`a,b`$.

For a fixed variance $`s_i^2`$, treat row $`i`$ as a column vector
$`b_i`$ and put $`\ell_i=s_i b_i/\|b_i\|`$. Otherwise $`\ell_i=b_i`$.
Stack the transposed $`\ell_i`$ as rows of $`L`$. `output = "factor"`
returns $`L`$ and the default `output = "gram"` returns $`R=LL^\top`$.
Scaling a row preserves every orthogonality condition. Positive pivots
give a positive-definite Gram matrix in exact arithmetic.

`standardize` defaults to unit variances. With an explicit `variances`
vector, a positive entry fixes that variance and `NA` leaves it free.
The compact vector uses the active lower triangle in column-major order
and can omit the pivots of fixed-variance rows. The header also supports
legacy layouts with all lower-triangular pivots or all $`p^2`$ positions
when `variances` is omitted.

### Forward direction and Jacobian

A free off-diagonal entry starts with $`\dot B_{ij}=\dot x_{ij}`$. A
free pivot starts with $`\dot B_{ii}=B_{ii}\dot x_{ii}`$. An omitted
pivot has zero direction. `dtransform` differentiates the completion in
the same order,
``` math
\dot B_{ij}=-\frac{
\langle\dot B_{i,<j},B_{j,<j}\rangle+
\langle B_{i,<j},\dot B_{j,<j}\rangle+B_{ij}\dot B_{jj}}
{B_{jj}}.
```

On a fixed-variance row write $`n=\|b_i\|`$, $`u=b_i/n`$, and
$`P=I-uu^\top`$. Then $`\dot\ell_i=(s_i/n)P\dot b_i`$. A free-variance
row simply passes $`\dot b_i`$ through. In factor mode the output
direction is $`\dot L`$. In Gram mode it is
``` math
\dot R=\dot L L^\top+L\dot L^\top.
```
The implementation sets derivatives of structurally constant Gram
entries exactly to zero. `jacobian` applies this same directional
calculation to each unit input direction and stacks the vectorized
outputs as columns. Unused full-layout input positions have zero
columns.

`factor_differential` handles the triangular completion and row
normalization. `output_differential` maps its result to a factor or Gram
direction, as above. In normalized rows `divide_by_norm` evaluates
$`z/\|b_i\|`$ using the largest absolute row entry as an intermediate
scale. This lets the implementation avoid squaring extreme raw
coordinates.

### Sending the gradient back

Let $`G`$ be the incoming matrix of derivatives. The reverse pass zeros
overwritten output copies and, for the Gram output, its constant
entries. `update_grad` passes $`A=G`$ to the factor in factor mode and
$`A=(G+G^\top)L`$ in Gram mode.

For each fixed-variance row with incoming column gradient $`g`$, replace
it by $`(s_i/n)Pg`$. Free rows keep their incoming gradients. Use $`A`$
for the resulting raw-factor adjoints. Reverse the triangular sweep. At
each completed entry define $`w=-A_{ij}/B_{jj}`$ and accumulate
``` math
\begin{aligned}
A_{i,<j}&\mathrel{+}=w B_{j,<j},&
A_{j,<j}&\mathrel{+}=w B_{i,<j},&
A_{jj}&\mathrel{+}=w B_{ij}.
\end{aligned}
```
Collect the active entries. A free log pivot contributes
$`B_{ii}A_{ii}`$ to its input, by the derivative of the exponential.
`output_seed` prepares $`G`$, and `pullback` applies the factor or Gram
derivative, the row normalization and `reverse_completion` in that
order. `add_input_gradient` clears input positions overwritten by the
forward output assignment before adding these contributions. Repeated
input indices accumulate. The header calls for distinct input and output
blocks when constructing the package-wide Jacobian.

### Directional reverse pass

`update_dgrad` differentiates the same three operations. In factor mode
the first seed is $`\dot A=\dot G`$. In Gram mode it is
``` math
\dot A=(\dot G+\dot G^\top)L+(G+G^\top)\dot L.
```

For a fixed-variance row use $`\dot n=u^\top\dot b_i`$,
$`\dot u=P\dot b_i/n`$ and $`\dot P=-\dot u u^\top-u\dot u^\top`$. If
$`a=(s_i/n)Pg`$ is the row’s reverse contribution, its direction is
``` math
\dot a=(s_i/n)(\dot P g+P\dot g)-(\dot n/n)a.
```

For each completed entry use
$`\dot w=-(\dot A_{ij}+w\dot B_{jj})/B_{jj}`$. For each of the three
updates above, a term $`w B`$ contributes $`\dot w B+w\dot B`$ to its
directional adjoint. A free log pivot finally contributes
$`\dot B_{ii}A_{ii}+B_{ii}\dot A_{ii}`$.

For a diagonal target all of this reduces to $`e^x`$ for a free factor
diagonal and $`e^{2x}`$ for a free variance. The header uses this direct
calculation. `outcomes` exposes the fitted factor $`L`$ in both output
modes.

Implementation in `src/transformations/LLt.h`.
