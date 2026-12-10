# 

# How latent evaluates and optimizes a model

A covariance model illustrates the division of work. The free parameters
might be selected entries of a loading matrix and the lower triangle of
a Cholesky factor. A transformation builds a covariance matrix from
those entries. An estimator evaluates how well that matrix accounts for
the data. A manifold specifies which changes to the free parameters are
admissible. Changing the estimator can therefore change the statistical
question while keeping the same covariance model and the same admissible
parameters.

This chapter follows one evaluation, one differentiation and one
optimization step. Each component has a separate formula page in the
[manifold](https://marcosjnez.github.io/latent/articles/manifolds/manifolds.md),
[transformation](https://marcosjnez.github.io/latent/articles/transformations/transformations.md)
and
[estimator](https://marcosjnez.github.io/latent/articles/estimators/estimators.md)
references. The companion [chapter on
uncertainty](https://marcosjnez.github.io/latent/articles/vcov.md)
follows the same derivatives after estimation.

### From coordinates to a scalar loss

Write $`\theta`$ for the parameters given to the optimizer. The model
setup records where each parameter belongs, the fixed entries of each
block, and the order in which the blocks must be evaluated. For example,
a transformation that reads a covariance matrix must follow the
transformation that constructs it. A fitted object retains both the
estimation coordinates and the values computed from them.

| Step | What passes between components |
|----|----|
| Manifold `param`, `retr` | Read each block of $`\theta`$ and make a trial point feasible when required. |
| Transformation `transform`, in model order | Compute each output from the inputs already in the workspace. |
| Estimator `param` and `F` | Read the quantities the criterion needs, prepare intermediate results, and add its contribution to the loss. |
| Estimator `G`, then transformation `update_grad` in reverse order | Accumulate derivatives of the loss back to the free parameters. |
| Manifold `proj` | Convert the resulting gradient into a gradient in the tangent space at the current point. |

Each value pass starts with a fresh copy of the fixed and initial model
entries. The code inserts the current free parameters into their
designated positions and runs the transformations in order. A fixed
variance therefore retains its supplied value. A model-implied variance
is recomputed whenever its inputs change.

Several estimators can participate in one fit. If their contributions
are $`f_1,\ldots,f_m`$, the optimizer minimizes $`F=\sum_j f_j`$. The
estimator driver resets the loss and derivative accumulators at the
beginning of their respective passes. The same parameter can reach
several terms, for example a fitted covariance in a discrepancy and a
log-determinant penalty. Both contributions then enter its gradient.
Model weights, signs and factors such as $`1/2`$ belong to the
individual criteria.

### One transformation explains the gradient

Consider one node $`y=t(x)`$. Write $`J`$ for its derivative at the
current $`x`$. To read the equations below, think of $`J`$ as a linear
map that takes a small change in $`x`$ and predicts the resulting change
in $`y`$. For matrix arguments, the inner product is
$`\langle A,B\rangle=\operatorname{tr}(A^\top B)`$. In an explicit
Jacobian the package stacks matrix columns.

Suppose a later part of the model has already supplied $`b`$, the
derivative of the total loss with respect to $`y`$. A small change $`u`$
in $`x`$ changes the loss through this node by
``` math
\langle b,Ju\rangle=\langle J^\top b,u\rangle .
```
Thus `update_grad` **adds** $`J^\top b`$ to the derivative for $`x`$. A
matrix-valued node can evaluate this expression using matrix products
without constructing $`J`$. Repeating the operation backwards through
the ordered list gives $`g=\nabla_\theta F`$. If $`x`$ also enters a
second node or an estimator directly, its derivative includes that
contribution as well.

### Differentiating the gradient in one direction

Newton methods need the change in $`g`$ along a proposed direction
$`u`$. Put a dot over a quantity to mean its derivative along that
**one** direction. For example, $`\dot\theta=u`$ and $`\dot g=H u`$ for
the ordinary Hessian $`H`$.

1.  Run the ordinary value and gradient passes at the point of interest.
    Their intermediate results are used again.
2.  Set the direction at every fixed coordinate to zero and seed the
    free coordinates with $`u`$. Run `dtransform` forwards. Each node
    computes $`\dot y=J\dot x`$.
3.  Call estimator `dG`. Each active criterion differentiates its own
    gradient along the changes in **all** its inputs.
4.  Run `update_dgrad` backwards. The contribution at one node is
    ``` math
    \dot a \mathrel{+}= J^\top\dot b+\dot J^\top b,
    \qquad \dot J=DJ(x)[\dot x].
    ```
    Here $`a`$ is the gradient accumulator for the input. The first term
    carries a changing downstream gradient. The second captures the
    curvature of the transformation itself.
5.  Read $`\dot g`$ from the free coordinates. Applying this procedure
    to one coordinate direction after another supplies the columns of an
    explicit Hessian when one is requested.

The implementation supplies these local derivative rules in C++. The
automatic part is their composition across the specified model. This
forward pass through the values and reverse pass through their
derivatives also handles nonlinear transformations with several inputs,
such as a matrix product in which both factors depend on $`\theta`$.

#### A one-parameter calculation you can check by hand

Take one Euclidean coordinate $`a`$, set $`v=\exp(a)`$, and use the
one-cell target criterion $`F=(v-y)^2/2`$, with observed target $`y`$
and unit weight. These are the [exponential
transformation](https://marcosjnez.github.io/latent/articles/transformations/exponential.md)
and the [target
estimator](https://marcosjnez.github.io/latent/articles/estimators/target.md)
in their scalar forms.

| Quantity | At a general $`a`$ | At $`a=0`$, $`y=3`$, $`u=1`$ |
|----|----|---:|
| Forward value and loss | $`v=e^a`$, $`F=(v-y)^2/2`$ | $`v=1`$, $`F=2`$ |
| Estimator gradient | $`b=v-y`$ | $`-2`$ |
| Free gradient | $`g=vb`$ | $`-2`$ |
| Forward direction | $`\dot v=vu`$, $`\dot b=\dot v`$ | $`1`$, $`1`$ |
| Directional free gradient | $`\dot g=v\dot b+\dot v\,b`$ | $`1-2=-1`$ |

Differentiating $`F(a)`$ twice directly gives $`F''(a)=v(2v-y)`$, which
agrees. Even a convex loss in $`v`$ can have negative curvature in
$`a`$. Omitting the derivative of the exponential’s Jacobian would give
the wrong sign in this example.

#### The same calculation with matrices

In a factor model without structural regressions, consider
``` math
\Sigma=\Lambda\Psi\Lambda^\top+\Theta .
```
Here $`\Lambda`$ contains loadings, $`\Psi`$ is the factor covariance,
and $`\Theta`$ is the residual covariance. If both covariance matrices
are symmetric, a perturbation gives
``` math
\dot\Sigma=\dot\Lambda\Psi\Lambda^\top+
\Lambda\dot\Psi\Lambda^\top+
\Lambda\Psi\dot\Lambda^\top+\dot\Theta .
```
For a symmetric incoming covariance gradient $`S`$, the reverse
contributions are
``` math
G_\Lambda=2S\Lambda\Psi,\qquad
G_\Psi=\Lambda^\top S\Lambda,\qquad
G_\Theta=S .
```
We can now read `update_dgrad` as ordinary product differentiation. If
the incoming gradient changes by a symmetric $`\dot S`$, the
contribution to the change in the loading gradient is
``` math
\dot G_\Lambda
=2\dot S\Lambda\Psi+2S\dot\Lambda\Psi+2S\Lambda\dot\Psi.
```
The first term comes from the changing estimator gradient. The other two
come from the changing covariance transformation. All three are needed
even though the optimizer only requested curvature along one direction.

These are full-matrix gradients. If a single covariance fills two
symmetric entries of an **input** matrix, its derivative is the sum of
the two entry derivatives. Conversely, an **output** that writes the
same storage coordinate twice contributes one stored value. The
matrix-output helper keeps its last written entry when it reads a
gradient back. Its incoming seed may consequently be asymmetric. The
general loading formula in the header is
$`G_\Lambda=S\Lambda\Psi^\top+S^\top\Lambda\Psi`$.

Another reverse step can follow immediately. If $`\Theta=LL^\top`$, the
Gram product passes $`(S+S^\top)L`$ to $`L`$. The sparse Cholesky rule
then propagates this gradient through the construction of $`L`$ to the
free lower-triangular coordinates. This includes any row normalization
or triangular completion required by the covariance model. [Structural
covariance
transformation](https://marcosjnez.github.io/latent/articles/transformations/sem_cov_model.md)
· [Sparse Cholesky
transformation](https://marcosjnez.github.io/latent/articles/transformations/LLt.md).

### From ordinary derivatives to manifold derivatives

The previous passes can differentiate a function in its surrounding
coordinates even when some directions are inadmissible. The tangent
space describes feasible first-order changes at the current point. The
Riemannian gradient $`r`$ satisfies
``` math
\langle r,u\rangle_{\theta}=g^\top u
\quad\text{for every tangent direction }u .
```
For Euclidean blocks $`r=g`$. On an embedded manifold with the induced
Euclidean metric, $`r`$ is the tangent projection of $`g`$. Other
metrics change this conversion. The
[simplex](https://marcosjnez.github.io/latent/articles/manifolds/simplex.md),
for example, weights the gradient by the current probabilities.

On the [unit
sphere](https://marcosjnez.github.io/latent/articles/manifolds/unit.md),
a point $`x`$ satisfies $`x^\top x=1`$, so $`x^\top u=0`$ for every
tangent direction. With $`\Pi_x v=v-x(x^\top v)`$, the manifold methods
give
``` math
r=\Pi_x g,\qquad
\operatorname{Hess}F(x)[u]=\Pi_x(Hu)-(x^\top g)u,\qquad
R_x(u)=\frac{x+u}{\|x+u\|}.
```
The second term in the Hessian accounts for the change in the tangent
space as $`x`$ moves. Even at a constrained optimum, an ordinary
gradient normal to the surface can contribute curvature. The retraction
$`R_x`$ converts a trial move into a feasible point. Each geometry
supplies its own formulas for these operations.

For a product of blocks, the manifold code applies the local rules block
by block. The ordinary $`Hu`$ entering those rules was computed for the
**whole** objective. Cross-block terms therefore survive when the
objective couples parameters on different blocks.

When tangent coordinates are requested, `get_rhess` assembles the basis
$`T`$ and checks $`T^\top T=I`$ in the stored Euclidean coordinates. It
forms the column $`K_j=T^\top\operatorname{Hess}F[T_j]`$ for each
tangent direction and returns $`(K+K^\top)/2`$ as `h`. In particular,
the simplex has a probability-dependent metric for its gradient and
Hessian, while this final change of coordinates uses the
Euclidean-orthonormal contrasts supplied by the simplex header.

### What the optimizers use

The [optimization
guide](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)
follows a proposed direction through step selection and shows how to
specify each method in a fit.

| Algorithm | Use of the pipeline |
|----|----|
| Gradient descent | Start from the negative manifold gradient. Evaluate the objective at feasible trial points to select a step. |
| L-BFGS | Use recent differences between parameter vectors and between their manifold-gradient vectors in the two-loop recursion. The implementation uses differences in the stored coordinates and skips unsuitable curvature pairs. |
| Newton–CG | Apply the manifold Hessian to directions inside truncated conjugate gradients. The resulting local quadratic model guides the trust-region or line-search step. Individual products suffice for this solve. |
| EM | At the current parameters compute posterior responsibilities. Freeze them for the numerical M step, then recompute the observed-data objective. For an HMM the E step also supplies expected transitions. |

For a line search, a proposed direction $`d`$ and step length $`\alpha`$
give the trial point $`R_\theta(\alpha d)`$. Armijo evaluates sufficient
decrease. Wolfe also checks the slope at the proposed point. The
trust-region method compares the actual loss decrease with the quadratic
prediction $`-d^\top(r+\operatorname{Hess}F[d]/2)`$. These
implementations use ordinary dot products in the stored parameter
coordinates.

For EM, the inner optimizer differentiates the expected complete-data
loss with the responsibilities fixed. The outer loop monitors the
relative change in the observed objective,
$`|F_{\mathrm{new}}-F_{\mathrm{old}}|/(1+|F_{\mathrm{old}}|)`$, and
computes the final observed-data gradient. At the parameter values used
to calculate the responsibilities, the fixed-responsibility and
observed-data gradients agree under the usual differentiation
conditions. Their Hessians can differ because the observed posterior
probabilities change with the parameters. After estimation,
[`lca()`](https://marcosjnez.github.io/latent/reference/lca.md) stores
`lca` or `lhmm` as the first criterion so subsequent Hessian
calculations use the observed-data objective. [Latent class
EM](https://marcosjnez.github.io/latent/articles/estimators/lcaEM.md) ·
[Hidden Markov
EM](https://marcosjnez.github.io/latent/articles/estimators/lhmmEM.md) ·
[Information-based standard
errors](https://marcosjnez.github.io/latent/articles/vcov.md).

### Finding a quantity in a fitted object

`hessian(fit)` returns ordinary curvature in the free estimation
coordinates. `latInspect(fit, "jacobian")` returns a square dependency
Jacobian for the transformed-parameter workspace. Its diagonal is one.
An off-diagonal entry combines the paths from a column quantity to a
downstream row quantity. For the usual rectangular Jacobian of reported
estimates with respect to fitted parameters, select both sets of labels
and take the reported-output rows and free-input columns. A Jacobian
describes the model mapping even when no loss term reads that output. A
Hessian concerns a particular objective.

The compiled entry points `get_grad`, `get_dgrad`, `get_hess` and
`get_rhess` expose the intermediate stages internally. In the C++
workspace `grad` and `dgrad` include transformed coordinates, `g` and
`dg` select the free coordinates, and `rg` and `dH` contain the manifold
gradient and its Hessian action. The component references give the local
formulas and identify any operations that a particular header leaves
unimplemented.

#### Checking a fitted CFA model in R

Fit a one-factor model with Cholesky coordinates for the variances. Pick
the direction that increases every free coordinate at unit speed. The
directional derivative routine returns the change in the gradient along
that direction.

``` r

library(latent)

fit <- lcfa(data = lavaan::HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4",
            positive = TRUE)

H <- hessian(fit)
u <- rep(1, nrow(H))
direction <- get_dgrad(fit, u)
max(abs(H %*% u - direction$dg))
```

The maximum difference in this example was below $`10^{-14}`$. Both
routes reach the same vector. A Newton–CG iteration can use the
directional route without constructing the full `H`. The [uncertainty
example](https://marcosjnez.github.io/latent/articles/vcov.html#a-residual-variance-in-the-cfa-example)
uses this same fit to obtain a standard error for a residual variance.
