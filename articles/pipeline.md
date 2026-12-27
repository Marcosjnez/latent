# 

# Fitting Pipeline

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
[transformation](https://marcosjnez.github.io/latent/articles/transformations/transformations.md),
[estimator](https://marcosjnez.github.io/latent/articles/estimators/estimators.md)
and
[optimization](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)
references. The section on [standard errors](#standard-errors) shows how
the same derivatives enter the sampling covariance after estimation.

### From coordinates to a scalar loss

Write \\\theta\\ for the parameters given to the optimizer. The model
setup records where each parameter belongs, the fixed entries of each
block, and the order in which the blocks must be evaluated. For example,
a transformation that reads a covariance matrix must follow the
transformation that constructs it. A fitted object retains both the
estimation coordinates and the values computed from them.

| Step | What passes between components |
|----|----|
| Manifold `param`, `retr` | Read each block of \\\theta\\ and make a trial point feasible when required. |
| Transformation `transform`, in model order | Compute each output from the inputs already in the workspace. |
| Estimator `param` and `F` | Read the quantities the criterion needs, prepare intermediate results, and add its contribution to the loss. |
| Estimator `G`, then transformation `update_grad` in reverse order | Accumulate derivatives of the loss back to the free parameters. |
| Manifold `proj` | Convert the resulting gradient into a gradient in the tangent space at the current point. |

Each value pass starts with a fresh copy of the fixed and initial model
entries. The code inserts the current free parameters into their
designated positions and runs the transformations in order. A fixed
variance therefore retains its supplied value. A model-implied variance
is recomputed whenever its inputs change.

Several estimators can participate in one fit. If the \\j\\th estimator
reads the model quantities \\z_j(\theta)\\, the optimizer minimizes

\\ F(\theta)=\sum\_{j=1}^m f_j\bigl(z_j(\theta)\bigr). \\

The estimator driver resets the loss and derivative accumulators at the
beginning of their respective passes. The same parameter can reach
several terms, for example a fitted covariance in a discrepancy and a
log-determinant penalty. Both contributions then enter its gradient.
Model weights, signs and factors such as \\1/2\\ belong to the
individual criteria.

### One transformation explains the gradient

Consider one node \\y=t(x)\\. Write \\J\\ for its derivative at the
current \\x\\. To read the equations below, think of \\J\\ as a linear
map that takes a small change in \\x\\ and predicts the resulting change
in \\y\\. For matrix arguments, the inner product is \\\langle
A,B\rangle=\operatorname{tr}(A^\top B)\\. In an explicit Jacobian the
package stacks matrix columns.

Suppose a later part of the model has already supplied \\b\\, the
derivative of the total loss with respect to \\y\\. A small change \\u\\
in \\x\\ changes the loss through this node by

\\ \langle b,Ju\rangle=\langle J^\top b,u\rangle . \\

Thus `update_grad` **adds** \\J^\top b\\ to the derivative for \\x\\. A
matrix-valued node can evaluate this expression using matrix products
without constructing \\J\\. Repeating the operation backwards through
the ordered list gives \\g=\nabla\_\theta F\\. If \\x\\ also enters a
second node or an estimator directly, its derivative includes that
contribution as well.

### Differentiating the gradient in one direction

Newton methods need the change in \\g\\ along a proposed direction
\\u\\. Put a dot over a quantity to mean its derivative along that
**one** direction. For example, \\\dot\theta=u\\ and \\\dot g=H u\\ for
the ordinary Hessian \\H\\.

1.  Run the ordinary value and gradient passes at the point of interest.
    Their intermediate results are used again.

2.  Set the direction at every fixed coordinate to zero and seed the
    free coordinates with \\u\\. Run `dtransform` forwards. Each node
    computes \\\dot y=J\dot x\\.

3.  Call estimator `dG`. Each active criterion differentiates its own
    gradient along the changes in **all** its inputs.

4.  Run `update_dgrad` backwards. The contribution at one node is

    \\ \begin{aligned} \dot J &= DJ(x)\[\dot x\],\\ \dot a &\gets \dot
    a+J^\top\dot b+\dot J^\top b. \end{aligned} \\

    Here \\a\\ is the gradient accumulator for the input. The first term
    carries a changing downstream gradient. The second captures the
    curvature of the transformation itself.

5.  Read \\\dot g\\ from the free coordinates. Applying this procedure
    to one coordinate direction after another supplies the columns of an
    explicit Hessian when one is requested.

The implementation supplies these local derivative rules in C++. The
automatic part is their composition across the specified model. This
forward pass through the values and reverse pass through their
derivatives also handles nonlinear transformations with several inputs,
such as a matrix product in which both factors depend on \\\theta\\.

#### A one-parameter calculation you can check by hand

Take one Euclidean coordinate \\a\\, set \\v=\exp(a)\\, and use the
one-cell target criterion \\F=(v-y)^2/2\\, with observed target \\y\\
and unit weight. These are the [exponential
transformation](https://marcosjnez.github.io/latent/articles/transformations/exponential.md)
and the [target
estimator](https://marcosjnez.github.io/latent/articles/estimators/target.md)
in their scalar forms.

| Quantity | At a general \\a\\ | At \\a=0\\, \\y=3\\, \\u=1\\ |
|----|----|---:|
| Forward value and loss | \\v=e^a\\, \\F=(v-y)^2/2\\ | \\v=1\\, \\F=2\\ |
| Estimator gradient | \\b=v-y\\ | \\-2\\ |
| Free gradient | \\g=vb\\ | \\-2\\ |
| Forward direction | \\\dot v=vu\\, \\\dot b=\dot v\\ | \\1\\, \\1\\ |
| Directional free gradient | \\\dot g=v\dot b+\dot v\\b\\ | \\1-2=-1\\ |

Differentiating \\F(a)\\ twice directly gives \\F''(a)=v(2v-y)\\, which
agrees. Even a convex loss in \\v\\ can have negative curvature in
\\a\\. Omitting the derivative of the exponential’s Jacobian would give
the wrong sign in this example.

#### The same calculation with matrices

In a factor model without structural regressions, consider

\\ \Sigma=\Lambda\Psi\Lambda^\top+\Theta . \\

Here \\\Lambda\\ contains loadings, \\\Psi\\ is the factor covariance,
and \\\Theta\\ is the residual covariance. If both covariance matrices
are symmetric, a perturbation gives

\\ \begin{aligned} \dot\Sigma &=
\dot\Lambda\Psi\Lambda^\top+\Lambda\dot\Psi\Lambda^\top\\ &\quad
+\Lambda\Psi\dot\Lambda^\top+\dot\Theta. \end{aligned} \\

For a symmetric incoming covariance gradient \\S\\, the reverse
contributions are

\\ \begin{aligned} G\_\Lambda &= 2S\Lambda\Psi,\\ G\_\Psi &=
\Lambda^\top S\Lambda,\\ G\_\Theta &= S. \end{aligned} \\

We can now read `update_dgrad` as ordinary product differentiation. If
the incoming gradient changes by a symmetric \\\dot S\\, the
contribution to the change in the loading gradient is

\\ \dot G\_\Lambda =2\bigl(\dot
S\Lambda\Psi+S\dot\Lambda\Psi+S\Lambda\dot\Psi\bigr). \\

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
\\G\_\Lambda=S\Lambda\Psi^\top+S^\top\Lambda\Psi\\.

Another reverse step can follow immediately. If \\\Theta=LL^\top\\, the
Gram product passes \\(S+S^\top)L\\ to \\L\\. The sparse Cholesky rule
then propagates this gradient through the construction of \\L\\ to the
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
Riemannian gradient \\r\\ satisfies

\\ \langle r,u\rangle\_{\theta}=g^\top u \qquad (u\in T\_\theta\mathcal
M). \\

Here \\T\_\theta\mathcal M\\ is the tangent space at \\\theta\\. For
Euclidean blocks \\r=g\\. On an embedded manifold with the induced
Euclidean metric, \\r\\ is the tangent projection of \\g\\. Other
metrics change this conversion. The
[simplex](https://marcosjnez.github.io/latent/articles/manifolds/simplex.md),
for example, weights the gradient by the current probabilities.

On the [unit
sphere](https://marcosjnez.github.io/latent/articles/manifolds/unit.md),
a point \\x\\ satisfies \\x^\top x=1\\, so \\x^\top u=0\\ for every
tangent direction. With \\\Pi_x v=v-x(x^\top v)\\, the manifold methods
give

\\ \begin{aligned} r &= \Pi_x g,\\ \operatorname{Hess}F(x)\[u\] &=
\Pi_x(Hu)-(x^\top g)u,\\ R_x(u) &= \frac{x+u}{\lVert x+u\rVert}.
\end{aligned} \\

The second term in the Hessian accounts for the change in the tangent
space as \\x\\ moves. Even at a constrained optimum, an ordinary
gradient normal to the surface can contribute curvature. The retraction
\\R_x\\ converts a trial move into a feasible point. Each geometry
supplies its own formulas for these operations.

For a product of blocks, the manifold code applies the local rules block
by block. The ordinary \\Hu\\ entering those rules was computed for the
**whole** objective. Cross-block terms therefore survive when the
objective couples parameters on different blocks.

When tangent coordinates are requested, `get_rhess` assembles the basis
\\T\\ and checks \\T^\top T=I\\ in the stored Euclidean coordinates. It
forms the column \\K_j=T^\top\operatorname{Hess}F\[T_j\]\\ for each
tangent direction and returns \\(K+K^\top)/2\\ as `h`. In particular,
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

For a line search, a proposed direction \\d\\ and step length \\\alpha\\
give the trial point \\R\_\theta(\alpha d)\\. Armijo evaluates
sufficient decrease. Wolfe also checks the slope at the proposed point.
The trust-region method compares the actual loss decrease with the
quadratic prediction \\-d^\top(r+\operatorname{Hess}F\[d\]/2)\\. These
implementations use ordinary dot products in the stored parameter
coordinates.

For EM, the inner optimizer differentiates the expected complete-data
loss with the responsibilities fixed. The outer loop monitors the
relative change in the observed objective,
\\\|F\_{\mathrm{new}}-F\_{\mathrm{old}}\|/(1+\|F\_{\mathrm{old}}\|)\\,
and computes the final observed-data gradient. At the parameter values
used to calculate the responsibilities, the fixed-responsibility and
observed-data gradients agree under the usual differentiation
conditions. Their Hessians can differ because the observed posterior
probabilities change with the parameters. After estimation,
[`lca()`](https://marcosjnez.github.io/latent/reference/lca.md) stores
`lca` or `lhmm` as the first criterion so subsequent Hessian
calculations use the observed-data objective. [Latent class
EM](https://marcosjnez.github.io/latent/articles/estimators/lcaEM.md) ·
[Hidden Markov
EM](https://marcosjnez.github.io/latent/articles/estimators/lhmmEM.md) ·
[Information-based standard errors](#standard-errors).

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
get_dgrad <- utils::getFromNamespace("get_dgrad", "latent")
direction <- get_dgrad(fit, u)
max(abs(H %*% u - direction$dg))
```

The maximum difference in this example was below \\10^{-14}\\. Both
routes reach the same vector. A Newton–CG iteration can use the
directional route without constructing the full `H`. The [uncertainty
example](#a-residual-variance-in-the-cfa-example) uses this same fit to
obtain a standard error for a residual variance.

### Standard errors

Consider a reported parameter such as a correlation. Even if it is
computed from three estimated covariances, a fitted model needs only one
joint sampling covariance for those inputs. The derivative of the
correlation tells us how to propagate that covariance. The same
principle applies when the inputs are estimates from an earlier fit. The
extra work in that case is to determine how the **new estimates
themselves** change when the earlier ones change.

#### What is stored

When standard errors are requested at fitting time, `fit@uncertainty`
contains `vcov` and `se` on the reported scale, together with the
matrices `H`, `B` and `C` when the inference method supplies them. A
component without a role for a method can be `NULL`. A saved joint
covariance, or a separately needed covariance on the original estimation
scale, is kept as inference metadata for later stages. Tables and
dependency Jacobians can be requested separately.

``` r

latInspect(fit, "vcov")
latInspect(fit, "se")
latInspect(fit, "parameter_table")
latInspect(fit, "table_se")
latInspect(fit, "jacobian")
```

`parameter_table` is unambiguous for a latent class fit, where `"table"`
has a separate response-pattern meaning. `vcov(fit)` retrieves the
reported covariance. A specific selection of model labels can be
requested with `parameters`. These quantities describe repeated-sample
variation of the estimates. For example, uncertainty about a fitted
transition probability is different from the probability of a subject’s
next latent state.

#### Start in the coordinates that were estimated

Let \\\theta\\ be the vector of free parameters and \\H\\ the derivative
of the estimating gradient with respect to \\\theta\\. For a regular,
unconstrained likelihood fit, with the **summed negative log
likelihood** as the objective, the observed-information covariance is
\\V\_\theta=H^{-1}\\. A discrepancy optimized on a different scale needs
the appropriate information calculation. For ordinary continuous CFA the
information routine replaces `cfa_fml` by `cfa_ml`. For the conditional
likelihood with observed predictors, it applies the pattern weight
\\n\_{\mathrm{pattern}}/2\\ to the discrepancy. After latent class or
HMM estimation by EM, the fitted model records the observed-data
estimator for derivatives. Inverting the curvature of an EM M step would
condition on its frozen responsibilities.

More generally, write \\P\\ for the inverse curvature operator used on
the free coordinates. If \\B\\ measures the sampling variation of the
estimating gradient **on the same scale**, the sandwich covariance is

\\ V\_\theta=P B P^\top . \\

| Fit or method | Where the sampling variation comes from |
|----|----|
| Ordinary likelihood information | The fitted log likelihood supplies its curvature. A separate \\B\\ is unnecessary. |
| Robust cross-sectional latent class model | One gradient \\s_r\\ per distinct response pattern, with frequency \\w_r\\. The implementation uses \\B=\frac{N}{N-1}\sum_r w_r s_r s_r^\top\\. Penalties enter \\H\\ but are kept out of the case scores. |
| Means and Pearson moments | With complete observations, the mean covariance is the sample covariance divided by \\N\\. Pearson moments use normal-theory covariance or an empirical fourth-moment covariance for robust inference. Pairwise estimation accounts for the overlap of observed cases where implemented. |
| Polychoric correlations and thresholds | The one-step fit uses a composite-likelihood sandwich. With an average loss, unweighted person scores \\s_i\\ in free coordinates give \\B=\sum_i s_i s_i^\top/N^2\\. The two-step fit propagates the threshold and pair estimators jointly. |
| Other source statistics | The saturated Gaussian moment fit uses its likelihood Hessian. The standalone Yule estimator supplies a diagonal matrix of pairwise sampling variances. It provides no estimated covariances between different pairs. |
| Conditional ULS or DWLS with observed predictors | The joint sampling covariance of the observed moments supplies \\B\\. Even with unit fitting weights, the moments can be correlated and can have different variances. |

##### Conditional least squares

For group \\g\\, let \\D_g\\ be the derivative of the fitted moments
with respect to the free parameters, \\W_g\\ the diagonal fitting
weights, and \\\Omega_g\\ the supplied asymptotic covariance of the
sample moments (called `NACOV`). Set \\J_g=W_gD_g\\. The expected
curvature and the middle matrix that `latent` returns are

\\ \begin{aligned} H\_{\mathrm{exp}} &= \sum_g a_gD_g^\top J_g,\\ B &=
\frac{1}{n\_\*}\sum_g b_gJ_g^\top\Omega_gJ_g. \end{aligned} \\

Write \\f_g=n_g/N\\ for the group’s fraction of the \\N\\ observations.
For conditional continuous or polychoric moments, \\a_g=b_g=f_g\\ and
\\n\_\*=N-G\\ for \\G\\ groups. For conditional Yule moments, \\a_g\\ is
the group’s objective weight, \\(n_g-1)/N\\, \\b_g=a_g^2/f_g\\, and
\\n\_\*=N\\. In particular, even in a single group the Yule weight
appears once in \\H\_{\mathrm{exp}}\\ and twice in \\B\\. The factors
cancel in the unpenalized expected-curvature sandwich.

An observed-information request or an added penalty can replace the
expected curvature by the fitted objective Hessian. Conditional ULS/DWLS
uses the moment sandwich for both information and robust requests. The
moment covariance itself reflects the assumptions used when it was
constructed. For example, continuous pairwise estimation under
conditional normality gives zero cross-covariance between the regression
and residual-covariance statistics. Its robust path estimates this block
from person-level contributions. The ordinary CFA likelihood has no
direct robust score routine, and the temporal latent class path has no
implemented trajectory-score sandwich. The latter supports inference
from the observed likelihood.

##### Constraints change the inverse

Uncertainty must respect the locally admissible parameter directions.
The fitting control `se_method` determines how the package constructs
\\P\\.

###### Hessian

When the choice of free coordinates already accounts for the
constraints, as with a covariance built from a Cholesky factor, invert
the free-coordinate Hessian.

\\ P=H^{-1}. \\

###### KKT

Let \\A\\ have the active constraint gradients as its columns. Estimate
the multipliers from \\g+A\lambda=0\\ and form the Hessian of the
Lagrangian. The upper left block of the inverse gives \\P\\.

\\ \begin{aligned} H_L &= H+\sum_j\lambda_j\nabla^2 c_j,\\\[4pt\]
\begin{bmatrix} P & \* \\ \* & \* \end{bmatrix} &= \begin{bmatrix} H_L &
A \\ A^\top & 0 \end{bmatrix}^{-1}. \end{aligned} \\

The code uses its numerical inverse routine and drops constraints with
zero gradient columns.

###### RH

Assemble the tangent-basis columns \\T\\, compute the matrix \\H_T\\ of
the [manifold
Hessian](#from-ordinary-derivatives-to-manifold-derivatives) on those
directions, and lift its inverse back to the original coordinates.

\\ P=T H_T^{-1}T^\top. \\

A direction excluded by the constraints has no free tangent variation.

#### Propagate covariance through a transformation

Suppose \\y=t(x)\\ and its local Jacobian is \\J\\. To first order,
\\\hat y-y\simeq J(\hat x-x)\\. For any previously available quantity
\\z\\, the two covariance blocks are

\\ \begin{aligned} V\_{yy} &= J V\_{xx}J^\top,\\ V\_{yz} &= J V\_{xz}.
\end{aligned} \\

The second formula is essential. If two outputs later meet in the same
transformation, their covariance contributes to the result. The ordinary
`vcov(fit, v, parameters = ...)` path seeds the free coordinates with
`v` and applies both formulas in dependency order. A staged fit can
instead select the required rows of the cumulative Jacobian and apply
them to its cached joint covariance. Both calculations implement the
same first-order delta method.

For a concrete example, suppose a reported quantity is a product
\\q=ab\\. Then

\\ \operatorname{Var}(\hat q)\simeq b^2 V\_{aa}+a^2 V\_{bb}+2ab V\_{ab}.
\\

Taking \\a=2\\, \\b=3\\, \\V\_{aa}=0.04\\, \\V\_{bb}=0.09\\ and
\\V\_{ab}=0.03\\ gives variance \\1.08\\ and standard error \\1.039\\.
Dropping the covariance gives \\0.72\\ and \\0.849\\. The same cross
term appears whether \\a\\ and \\b\\ originated in one fit or in
different stages. Standard errors are the square roots of the final
diagonal. The R routine sets negligible negative diagonal entries from
roundoff to zero and warns about materially negative ones.

##### A residual variance in the CFA example

For the [one-factor fit above](#checking-a-fitted-cfa-model-in-r),
suppose we want the standard error of the residual variance of `x1`. Its
label is in the first diagonal entry of `theta`. The free coordinates
include the log pivot used to construct that variance. Extract one
Jacobian row to translate uncertainty between the two scales.

``` r

variance <- fit@modelInfo$trans$theta[1, 1]
inputs <- fit@modelInfo$parameters_labels
J <- jacobian(fit, parameters = c(variance, inputs))
J <- as.matrix(J[variance, inputs, drop = FALSE])
V <- information(fit)$VCOV

sqrt(drop(J %*% V %*% t(J)))
latInspect(fit, "se", parameters = variance, sort = FALSE)
```

Both calculations give **0.1459** for this residual variance’s standard
error. The first uses the free-coordinate covariance and an explicit
derivative. The second asks for the reported parameter directly.

#### When a later step depends on estimates from an earlier step

Let \\\alpha\\ collect the earlier coordinates, with joint covariance
\\A\\. Let \\\beta\\ collect the new ones. During the second fit the
value of \\\hat\alpha\\ is fixed, but it would vary in a new sample. To
see the effect on \\\hat\beta\\, write the second fit’s stationarity
equation as \\g\_\beta(\alpha,\beta)=0\\. Differentiating gives

\\ \begin{aligned} H\\d\beta+C^\top d\alpha &= 0,\\ H &= \frac{\partial
g\_\beta}{\partial\beta},\\ C^\top &= \frac{\partial
g\_\beta}{\partial\alpha}. \end{aligned} \\

Thus the local sensitivity of the new fit is \\K=-P C^\top\\. In package
notation **rows of `C` belong to the previous estimates and columns
belong to the current ones**. The unrestricted model used for
differentiation contains both sets of labels, so the cross-Hessian comes
from the same derivatives described in the [gradient
calculation](#differentiating-the-gradient-in-one-direction). The
earlier parameter values remain at their estimates during this
evaluation.

| Construction | Current covariance \\V\_{\beta\beta}\\ | Cross-covariance \\V\_{\alpha\beta}\\ |
|----|----|----|
| Deterministic `multistep` | \\K A K^\top\\ | \\A K^\top\\ |
| Ordinary stochastic `multistage` recursion | \\V\_{\mathrm{conditional}}+K A K^\top\\ | \\A K^\top\\ |

A deterministic step is an optimization whose data inputs, for this
purpose, are the earlier estimated statistics. For example, a rotation
selected from fitted loadings inherits uncertainty from the original
solution. A stochastic stage additionally estimates parameters from
observations. Its conditional covariance is the variation assigned to
that fit with the earlier estimates held fixed. For sensitivity \\K\\,
the code uses the inverse curvature of the actual fitting objective. It
reuses the conditional inverse only when the two objectives coincide.
The ordinary recursion adds the conditional covariance without a
separate empirical covariance between the conditional innovation and the
parent estimates. Where a joint person-level influence calculation is
implemented, as in the ML adjustment below, that dependence can be
included directly.

In these ordinary staged objects, `B` means \\C^\top A C\\, the part of
the current estimating-gradient covariance propagated from previous
estimates. This differs from the empirical score covariance also called
`B` in a one-stage sandwich. The result retained for the next stage is
the joint block

\\ \begin{pmatrix} A & A K^\top\\ K A & V\_{\beta\beta} \end{pmatrix}.
\\

If only some previous coordinates appear in the new objective, only
their rows enter \\C\\. The package still carries the covariances
linking them to other retained coordinates. This allows a third stage to
use an earlier estimate again. A compatible stored joint block is
reused. For multiple source fits, blocks are matched by parameter label
and overlapping supplied entries must agree. Disjoint blocks with no
supplied cross-covariance enter the assembly with zero cross-block
entries. A joint source block is needed to represent dependence between
such sources.

As a sign check, consider a deterministic step minimizing
\\(\beta-2\alpha)^2/2\\. Here \\H=1\\, \\C=-2\\ and \\K=2\\. An earlier
variance of \\0.04\\ yields variance \\0.16\\ for \\\hat\beta\\ and
covariance \\0.08\\ between the two estimates. A conditional variance of
\\0.09\\ from a stochastic stage under the ordinary recursion would
bring the current variance to \\0.25\\.

#### Classification-error adjustment with shared participants

With `lca(..., adjustment = "ml")`, each participant can contribute to
the measurement fit, to estimated classification probabilities, and to
the structural fit. The implementation uses their **joint person-level
contributions**. Both requested inference types use this calculation.

Let \\p\_{rk}\\ be the fitted posterior probability of class \\k\\ for
response pattern \\r\\. Let \\a\_{rj}\\ be its weight for assignment to
class \\j\\. For proportional assignment \\a\_{rj}=p\_{rj}\\, and for
modal assignment it is the indicator of the winning class. With pattern
frequencies \\w_r\\, the classification matrix has entries

\\ D\_{kj}=\frac{\sum_r w_r p\_{rk}a\_{rj}}{\sum_r w_r p\_{rk}} . \\

Thus a row is conditional on the true latent class and a column
identifies the assigned class. To see the direct effect of frequency
variation, set \\m_k=\sum_r w_r p\_{rk}\\. Holding the fitted posteriors
fixed, the change in \\D\_{kj}\\ per additional observation of pattern
\\r\\ is \\p\_{rk}(a\_{rj}-D\_{kj})/m_k\\. The graph also supplies the
change in \\D\\ through the fitted measurement parameters. The
structural fit uses reference logits \\\log D\_{kj}-\log D\_{k1}\\ for
\\j\>1\\. For proportional assignment, the posterior also determines the
fractional structural likelihood weights, so their derivatives enter the
cross-stage sensitivity. Fractional contributions are first added within
each person.

Write \\L\\ for the matrix of person-level influences on the earlier
estimates and classification logits, and \\S\\ for the matrix of direct
structural log-likelihood scores. With the same cross-derivative
convention as above, the implementation computes

\\ \begin{aligned} S\_{\mathrm{eff}} &= S-L C,\\ U &= \begin{bmatrix} L
& S\_{\mathrm{eff}}P \end{bmatrix}. \end{aligned} \\

Each row \\U_i\\ is the influence per additional observation, so it
already carries the estimation-scale normalization. With frequency
weights \\w_i\\ and weighted mean \\\bar U\\, the joint covariance is
\\\sum_i w_i(U_i-\bar U)^\top(U_i-\bar U)\\. The off-diagonal blocks
include contributions from the same participants in both fits. With
modal assignment the derivative holds each observed pattern’s winner
fixed. This is a local derivative for discrete indicators with unique
winners and an approximation for continuous or mixed indicators. At a
tie, the implementation chooses the first maximizing class and
differentiates that branch. The assignment rule need not be
differentiable there. Use `latInspect(fit, "classification_error_se")`
to inspect cell standard errors or
`latInspect(fit, "classification_error_vcov")` for their joint
covariance. [Classification-error
transformation](https://marcosjnez.github.io/latent/articles/transformations/classification_error.md).

The main implementation points are `R/uncertainty.R` for storage and
retrieval, `R/information_latent.R` and `R/robust_llca.R` for direct
covariance, `R/covariance_utils.R` for constrained inversion, and
`R/se_multistage.R`, `R/se_multistep.R` and
`R/ml_adjustment_uncertainty.R` for propagation between fits.
