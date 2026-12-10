# 

# Selected constraints on a Gram matrix

A partially oblique $`p\times q`$ matrix $`X`$ allows the model to
choose which columns must have unit length and which pairs must be
perpendicular. A symmetric mask $`M`$ describes the constraints on
$`K=X^\mathsf T X`$. A zero on the diagonal fixes the corresponding
entry of $`K`$ to one. A zero off the diagonal fixes it to zero. A one
leaves the entry free. For example, unit-length columns 1 and 2 can
correlate when $`M_{11}=M_{22}=0`$ and $`M_{12}=M_{21}=1`$.

### Computing a tangent gradient

`choose_poblq` validates the mask with `check_poblq_constraints`.
`poblq_constraint_pairs` lists one copy of each constrained pair.
`param` forms $`X`$ and its Gram matrix $`K`$. Write $`\Pi`$ for the
operation that keeps only the constrained entries of a symmetric matrix.
Tangent directions satisfy $`\Pi(X^\mathsf T U+U^\mathsf T X)=0`$.

`normal_coefficients` finds a symmetric matrix $`A`$ supported on the
constrained entries. For any ambient matrix $`Z`$, it solves

``` math
\Pi(KA+AK)=\Pi(X^\mathsf T Z+Z^\mathsf T X),\qquad A=\Pi(A).
```

The normal component is $`XA`$. `project` subtracts it to give
$`P_X(Z)=Z-XA`$. If $`A_G`$ denotes this solution for the ambient
gradient $`G`$ and $`\dot G=DG(X)[U]`$, then `proj` and `hess` give

``` math
\operatorname{grad}f=P_X(G),\qquad
\operatorname{Hess}f[U]=P_X(\dot G-U A_G).
```

`poblq_constraint_basis` builds Frobenius-orthonormal symmetric matrix
units $`B_r`$ on the constrained pairs. For $`i\ne j`$ it places
$`1/\sqrt2`$ in both entries of a pair. `poblq_lyap` solves for the
coefficients of $`A`$ in this basis. Its system matrix has entries
$`\langle B_r,KB_s+B_sK\rangle_F`$. The code uses a Cholesky solve and
checks its residual. With an empty constraint set, $`A=0`$.

The separate `lyap_sym` helper solves the unrestricted equation
$`KA+AK=W`$. For $`K=V\operatorname{diag}(\lambda)V^\mathsf T`$, it
divides entry $`(i,j)`$ of $`V^\mathsf T W V`$ by
$`\lambda_i+\lambda_j`$ and transforms back. The masked projection above
uses the restricted system.

### Retraction and derivatives

`poblq_retract` visits the columns of the trial matrix in order. For
column $`y_j`$, let $`Q_j`$ span the already retracted columns that must
be perpendicular to it, with $`Q_j`$ orthonormal. The new column starts
at $`(I-Q_jQ_j^\mathsf T)y_j`$ and is normalized only if its diagonal
mask entry is zero. `retr` and `poblq` use this procedure. `rpoblq`
applies it to a random Gaussian matrix.

`dconstraints` appends derivatives of the selected entries of
$`C(X)=X^\mathsf T X-I_q`$. They are the corresponding entries of

``` math
DC[U]=X^\mathsf T U+U^\mathsf T X,\qquad
D^2C[U,V]=U^\mathsf T V+V^\mathsf T U .
```

At a regular point with $`r`$ constrained pairs, `tangent_basis` finds
the orthogonal complement of the $`r`$ columns
$`\operatorname{vec}(XB_r)`$. `outcomes` returns the resulting $`pq-r`$
orthonormal directions in the full coordinate layout as `tangent_basis`.

Source file `src/manifolds/poblq.h`.
