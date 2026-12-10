# 

# Oblique blocks with perpendicular subspaces

A square $`p\times p`$ matrix $`X`$ is partitioned into groups of
unit-length columns. Columns in the same oblique group may correlate.
Different groups are perpendicular. Unlisted columns form a final
orthonormal group. For example, an oblique group containing factors 1
and 3 permits their correlation while requiring each to be perpendicular
to all remaining factors.

`check_poblq_blocks_oblique` reads block sizes or disjoint lists of
one-based factor positions. `choose_poblq_blocks` orders columns
internally by block and `poblq_blocks_constraints` builds the Gram
constraint mask. The optimizer keeps the original parameter indexing. In
the following equations $`X_i`$ denotes the columns of group $`i`$ in
the internal order.

### Gradient and directional curvature

`param` forms $`X`$ and caches the eigensystems of the oblique Gram
matrices $`K_i=X_i^\mathsf T X_i`$. For the orthonormal group $`o`$,
$`K_o=I`$. Given an ambient matrix $`Z`$, `normal_coefficients`
constructs a symmetric block matrix $`A`$.

- On the diagonal of an **oblique block**, $`A_{ii}`$ keeps only the
  diagonal of $`X_i^\mathsf T Z_i`$.
- For the **orthonormal block**,
  $`A_{oo}=(X_o^\mathsf T Z_o+Z_o^\mathsf T X_o)/2`$.
- For two different groups, $`A_{ij}`$ solves the Sylvester equation
  $`K_iA_{ij}+A_{ij}K_j=X_i^\mathsf T Z_j+Z_i^\mathsf T X_j`$ and
  $`A_{ji}=A_{ij}^\mathsf T`$.

`solve_blocks_sylvester` uses the two eigenbases, dividing each
transformed right-hand-side entry by the sum of its two eigenvalues. For
the orthonormal block the corresponding eigenvalue is one. `project`
gives $`P_X(Z)=Z-XA(Z)`$. With gradient $`G`$, tangent direction $`U`$,
and $`\dot G=DG(X)[U]`$, `proj` and `hess` compute

``` math
\operatorname{grad}f=P_X(G),\qquad
\operatorname{Hess}f[U]=P_X\bigl(\dot G-U A(G)\bigr).
```

### Block retraction

`poblq_blocks_retract` builds the groups in order from the trial matrix
$`Y=X+U`$. Start with $`P=0`$, the projector onto the previously
accepted groups. For each oblique group, form $`Z_i=(I-P)Y_i`$ and
normalize each column to obtain $`R_i`$. Then update

``` math
P\ \leftarrow\ P+R_i(R_i^\mathsf T R_i)^{-1}R_i^\mathsf T.
```

For the final orthonormal group, if present, set $`Z_o=(I-P)Y_o`$ and
$`R_o=Z_o(Z_o^\mathsf T Z_o)^{-1/2}`$. Each projected block must have
full column rank. `retr` writes the retracted matrix into the block’s
coordinates.

### Constraint derivatives and output

The inherited `dconstraints` records the required entries of
$`X^\mathsf T X-I`$. Their first and second derivatives in directions
$`U,V`$ are the matching entries of $`X^\mathsf T U+U^\mathsf T X`$ and
$`U^\mathsf T V+V^\mathsf T U`$. The inherited `tangent_basis` finds the
null space of these first derivatives. If the oblique groups have sizes
$`b_i`$, the number of independent constraints is

``` math
r=\frac{p(p+1)}2-\sum_i\frac{b_i(b_i-1)}2 .
```

`outcomes` returns the $`p^2-r`$ tangent basis columns, embedded in the
full coordinate vector, as `tangent_basis`.

Source files `src/manifolds/poblq_blocks.h` and `src/manifolds/poblq.h`.
