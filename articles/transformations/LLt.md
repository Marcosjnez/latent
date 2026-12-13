# 

# Sparse positive-definite covariance and correlation matrices

A structural zero in a covariance matrix is an orthogonality condition
on two rows of its Cholesky factor. The corresponding factor entry may
be nonzero. This transformation builds a lower triangular factor with
positive diagonal, completes its rows to satisfy the specified zeros,
and optionally fixes row lengths to control variances.

### transform

The symmetric binary `target` describes allowed covariances. Write \\B\\
for the raw lower triangle. Free off-diagonal entries are unconstrained
input coordinates. A free diagonal pivot is \\B\_{ii}=\exp(x\_{ii})\\,
and an omitted pivot is one. Sweep rows from top to bottom and columns
from left to right. At a required zero \\(i,j)\\, \\i\>j\\, set

\\ B\_{ij} = -\frac{\langle B\_{i,\<j},B\_{j,\<j}\rangle}{B\_{jj}}. \\

Here \\B\_{i,\<j}\\ contains row \\i\\ up to column \\j-1\\. This solves
the condition that rows \\i\\ and \\j\\ have zero inner product.

For example, with three variables and only covariance \\(3,2)\\ fixed at
zero, unit raw pivots give

\\ B = \begin{pmatrix} 1 & 0 & 0\\ a & 1 & 0\\ b & -ab & 1
\end{pmatrix}. \\

The second and third rows have inner product \\ab-ab=0\\ for every
\\a,b\\.

Treat row \\i\\ as a column vector \\b_i\\ and stack the transposed
\\\ell_i\\ as rows of \\L\\, where

\\ \ell_i = \begin{cases} s_i b_i/\\b_i\\ & \text{for a fixed variance
}s_i^2,\\ b_i & \text{for a free variance}. \end{cases} \\

`output = "factor"` returns \\L\\ and the default `output = "gram"`
returns \\R=LL^\top\\. Scaling a row preserves every orthogonality
condition. Positive pivots give a positive-definite Gram matrix in exact
arithmetic.

`standardize` defaults to unit variances. With an explicit `variances`
vector, a positive entry fixes that variance and `NA` leaves it free.
The compact vector uses the active lower triangle in column-major order
and can omit the pivots of fixed-variance rows. The header also supports
legacy layouts with all lower-triangular pivots or all \\p^2\\ positions
when `variances` is omitted.

### update_grad

Let \\G\\ be the incoming matrix of derivatives. The reverse pass zeros
overwritten output copies and, for the Gram output, its constant
entries. The gradient passed to the factor is

\\ A = \begin{cases} G & \text{in factor mode},\\ (G+G^\top)L & \text{in
Gram mode}. \end{cases} \\

For a fixed-variance row write \\n=\\b_i\\\\, \\u=b_i/n\\ and
\\P=I-uu^\top\\. Replace its incoming column gradient \\g\\ by
\\a=(s_i/n)Pg\\. Free rows keep their incoming gradients. Use \\A\\ for
the resulting raw-factor adjoints.

Reverse the triangular sweep. At each completed entry define
\\w=-A\_{ij}/B\_{jj}\\ and accumulate

\\ \begin{aligned} A\_{i,\<j} &\gets A\_{i,\<j}+w B\_{j,\<j},\\
A\_{j,\<j} &\gets A\_{j,\<j}+w B\_{i,\<j},\\ A\_{jj} &\gets A\_{jj}+w
B\_{ij}. \end{aligned} \\

Collect the active entries. A free log pivot contributes
\\B\_{ii}A\_{ii}\\ to its input, by the derivative of the exponential.
`output_seed` prepares \\G\\, and `pullback` applies the factor or Gram
derivative, the row normalization and `reverse_completion` in that
order. `add_input_gradient` clears input positions overwritten by the
forward output assignment before adding these contributions. Repeated
input indices accumulate. The header calls for distinct input and output
blocks when constructing the package-wide Jacobian.

### dtransforms

A free off-diagonal entry starts with \\\dot B\_{ij}=\dot x\_{ij}\\. A
free pivot starts with \\\dot B\_{ii}=B\_{ii}\dot x\_{ii}\\. An omitted
pivot has zero direction. Differentiating the completion in the same
order gives

\\ \begin{aligned} c\_{ij} &= \langle\dot B\_{i,\<j},B\_{j,\<j}\rangle+
\langle B\_{i,\<j},\dot B\_{j,\<j}\rangle,\\ \dot B\_{ij} &=
-\frac{c\_{ij}+B\_{ij}\dot B\_{jj}}{B\_{jj}}. \end{aligned} \\

On a fixed-variance row \\\dot\ell_i=(s_i/n)P\dot b_i\\. A free-variance
row simply passes \\\dot b_i\\ through. In factor mode the output
direction is \\\dot L\\. In Gram mode it is

\\ \dot R = \dot L L^\top+L\dot L^\top. \\

The implementation sets derivatives of structurally constant Gram
entries exactly to zero.

`factor_differential` handles the triangular completion and row
normalization. `output_differential` maps its result to a factor or Gram
direction, as above. In normalized rows `divide_by_norm` evaluates
\\z/\\b_i\\\\ using the largest absolute row entry as an intermediate
scale. This lets the implementation avoid squaring extreme raw
coordinates.

### update_dgrad

Differentiate the same three operations. The initial gradient change for
the factor is

\\ \dot A = \begin{cases} \dot G & \text{factor},\\ (\dot G+\dot
G^\top)L+(G+G^\top)\dot L & \text{Gram}. \end{cases} \\

For a fixed-variance row the change in the reverse contribution \\a\\
follows from

\\ \begin{aligned} \dot n &= u^\top\dot b_i,\\ \dot u &= P\dot b_i/n,\\
\dot P &= -\dot u u^\top-u\dot u^\top,\\ \dot a &= \frac{s_i}{n}(\dot P
g+P\dot g)-\frac{\dot n}{n}a. \end{aligned} \\

For each completed entry use

\\ \dot w = -\frac{\dot A\_{ij}+w\dot B\_{jj}}{B\_{jj}}. \\

In each of the three updates above, a term \\w B\\ contributes \\\dot w
B+w\dot B\\ to its directional adjoint. A free log pivot finally
contributes \\\dot B\_{ii}A\_{ii}+B\_{ii}\dot A\_{ii}\\.

### jacobian

For input direction \\\dot x=e_k\\, write \\\dot L_k\\ for the
corresponding factor direction. The \\k\\th Jacobian column is

\\ J\_{\cdot k} = \begin{cases} \operatorname{vec}(\dot L_k) & \text{in
factor mode},\\ \operatorname{vec}(\dot L_k L^\top+L\dot L_k^\top) &
\text{in Gram mode}. \end{cases} \\

Unused full-layout input positions have zero columns. For a diagonal
target, a free log pivot \\x\\ gives a factor diagonal \\e^x\\ or a
variance \\e^{2x}\\. The header uses the corresponding slopes \\e^x\\
and \\2e^{2x}\\ directly. `outcomes` exposes the fitted factor \\L\\ in
both output modes.

Implementation in `src/transformations/LLt.h`.
