# 

# From parameter estimates to standard errors

Consider a reported parameter such as a correlation. Even if it is
computed from three estimated covariances, a fitted model needs only one
joint sampling covariance for those inputs. The derivative of the
correlation tells us how to propagate that covariance. The same
principle applies when the inputs are estimates from an earlier fit. The
extra work in that case is to determine how the **new estimates
themselves** change when the earlier ones change.

### What is stored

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

### Start in the coordinates that were estimated

Let $`\theta`$ be the vector of free parameters and $`H`$ the derivative
of the estimating gradient with respect to $`\theta`$. For a regular,
unconstrained likelihood fit, with the **summed negative log
likelihood** as the objective, the observed-information covariance is
$`V_\theta=H^{-1}`$. A discrepancy optimized on a different scale needs
the appropriate information calculation. For ordinary continuous CFA the
information routine replaces `cfa_fml` by `cfa_ml`. For the conditional
likelihood with observed predictors, it applies the pattern weight
$`n_{\mathrm{pattern}}/2`$ to the discrepancy. After latent class or HMM
estimation by EM, the fitted model records the observed-data estimator
for derivatives. Inverting the curvature of an EM M step would condition
on its frozen responsibilities.

More generally, write $`P`$ for the inverse curvature operator used on
the free coordinates. If $`B`$ measures the sampling variation of the
estimating gradient **on the same scale**, the sandwich covariance is
``` math
V_\theta=P B P^\top .
```

| Fit or method | Where the sampling variation comes from |
|----|----|
| Ordinary likelihood information | The fitted log likelihood supplies its curvature. A separate $`B`$ is unnecessary. |
| Robust cross-sectional latent class model | One gradient $`s_r`$ per distinct response pattern, with frequency $`w_r`$. The implementation uses $`B=\frac{N}{N-1}\sum_r w_r s_r s_r^\top`$. Penalties enter $`H`$ but are kept out of the case scores. |
| Means and Pearson moments | With complete observations, the mean covariance is the sample covariance divided by $`N`$. Pearson moments use normal-theory covariance or an empirical fourth-moment covariance for robust inference. Pairwise estimation accounts for the overlap of observed cases where implemented. |
| Polychoric correlations and thresholds | The one-step fit uses a composite-likelihood sandwich. With an average loss, unweighted person scores $`s_i`$ in free coordinates give $`B=\sum_i s_i s_i^\top/N^2`$. The two-step fit propagates the threshold and pair estimators jointly. |
| Other source statistics | The saturated Gaussian moment fit uses its likelihood Hessian. The standalone Yule estimator supplies a diagonal matrix of pairwise sampling variances. It provides no estimated covariances between different pairs. |
| Conditional ULS or DWLS with observed predictors | The joint sampling covariance of the observed moments supplies $`B`$. Even with unit fitting weights, the moments can be correlated and can have different variances. |

#### Conditional least squares

For group $`g`$, let $`D_g`$ be the derivative of the fitted moments
with respect to the free parameters, $`W_g`$ the diagonal fitting
weights, and $`\Omega_g`$ the supplied asymptotic covariance of the
sample moments (called `NACOV`). Set $`J_g=W_gD_g`$. The expected
curvature and the middle matrix that `latent` returns are
``` math
H_{\mathrm{exp}}=\sum_g a_gD_g^\top J_g,\qquad
B=\frac{1}{n_*}\sum_g b_gJ_g^\top\Omega_gJ_g .
```
Write $`f_g=n_g/N`$ for the group’s fraction of the $`N`$ observations.
For conditional continuous or polychoric moments, $`a_g=b_g=f_g`$ and
$`n_*=N-G`$ for $`G`$ groups. For conditional Yule moments, $`a_g`$ is
the group’s objective weight, $`(n_g-1)/N`$, $`b_g=a_g^2/f_g`$, and
$`n_*=N`$. In particular, even in a single group the Yule weight appears
once in $`H_{\mathrm{exp}}`$ and twice in $`B`$. The factors cancel in
the unpenalized expected-curvature sandwich.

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

#### Constraints change the inverse

Uncertainty must respect the locally admissible parameter directions.
The fitting control `se_method` determines how the package constructs
$`P`$.

- **Hessian.** Invert the free-coordinate Hessian. This is the natural
  calculation when constraints have already been handled by the choice
  of free coordinates, as with a covariance built from a Cholesky
  factor.
- **KKT.** Let $`A`$ have the active constraint gradients as its columns
  and $`H_L=H+\sum_j\lambda_j\nabla^2 c_j`$ be the Hessian of the
  Lagrangian. Multipliers are estimated from $`g+A\lambda=0`$. Take the
  parameter block of the inverse of
  $`\left[\begin{smallmatrix}H_L&A\\A^\top&0\end{smallmatrix}\right]`$.
  The code uses its numerical inverse routine and drops constraints with
  zero gradient columns.
- **RH.** Assemble tangent-basis columns $`T`$, compute the matrix
  $`H_T`$ of the manifold Hessian on those directions, and lift its
  inverse back to the original coordinates, $`P=T H_T^{-1}T^\top`$. A
  direction excluded by the constraints has no free tangent variation.
  [Manifold derivatives in the fitting
  pipeline](https://marcosjnez.github.io/latent/articles/pipeline.html#from-ordinary-derivatives-to-manifold-derivatives).

### Propagate covariance through a transformation

Suppose $`y=t(x)`$ and its local Jacobian is $`J`$. To first order,
$`\hat y-y\simeq J(\hat x-x)`$. For any previously available quantity
$`z`$, two blocks follow:
``` math
V_{yy}=J V_{xx}J^\top,\qquad V_{yz}=J V_{xz}.
```
The second formula is essential. If two outputs later meet in the same
transformation, their covariance contributes to the result. The ordinary
`vcov(fit, v, parameters = ...)` path seeds the free coordinates with
`v` and applies both formulas in dependency order. A staged fit can
instead select the required rows of the cumulative Jacobian and apply
them to its cached joint covariance. Both calculations implement the
same first-order delta method.

For a concrete example, suppose a reported quantity is a product
$`q=ab`$. Then
``` math
\operatorname{Var}(\hat q)\simeq
b^2 V_{aa}+a^2 V_{bb}+2ab V_{ab}.
```
Taking $`a=2`$, $`b=3`$, $`V_{aa}=0.04`$, $`V_{bb}=0.09`$ and
$`V_{ab}=0.03`$ gives variance $`1.08`$ and standard error $`1.039`$.
Dropping the covariance gives $`0.72`$ and $`0.849`$. The same cross
term appears whether $`a`$ and $`b`$ originated in one fit or in
different stages. Standard errors are the square roots of the final
diagonal. The R routine sets negligible negative diagonal entries from
roundoff to zero and warns about materially negative ones.

#### A residual variance in the CFA example

For the [one-factor fit in the pipeline
chapter](https://marcosjnez.github.io/latent/articles/pipeline.html#checking-a-fitted-cfa-model-in-r),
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

### When a later step depends on estimates from an earlier step

Let $`\alpha`$ collect the earlier coordinates, with joint covariance
$`A`$. Let $`\beta`$ collect the new ones. During the second fit the
value of $`\hat\alpha`$ is fixed, but it would vary in a new sample. To
see the effect on $`\hat\beta`$, write the second fit’s stationarity
equation as $`g_\beta(\alpha,\beta)=0`$. Differentiating gives
``` math
H\,d\beta+C^\top d\alpha=0,\qquad
H=\frac{\partial g_\beta}{\partial\beta},\qquad
C^\top=\frac{\partial g_\beta}{\partial\alpha}.
```
Thus the local sensitivity of the new fit is $`K=-P C^\top`$. In package
notation **rows of `C` belong to the previous estimates and columns
belong to the current ones**. The unrestricted model used for
differentiation contains both sets of labels, so the cross-Hessian comes
from the same derivatives described in the
[pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md).
The earlier parameter values remain at their estimates during this
evaluation.

| Construction | Current covariance $`V_{\beta\beta}`$ | Cross-covariance $`V_{\alpha\beta}`$ |
|----|----|----|
| Deterministic `multistep` | $`K A K^\top`$ | $`A K^\top`$ |
| Ordinary stochastic `multistage` recursion | $`V_{\mathrm{conditional}}+K A K^\top`$ | $`A K^\top`$ |

A deterministic step is an optimization whose data inputs, for this
purpose, are the earlier estimated statistics. For example, a rotation
selected from fitted loadings inherits uncertainty from the original
solution. A stochastic stage additionally estimates parameters from
observations. Its conditional covariance is the variation assigned to
that fit with the earlier estimates held fixed. For sensitivity $`K`$,
the code uses the inverse curvature of the actual fitting objective. It
reuses the conditional inverse only when the two objectives coincide.
The ordinary recursion adds the conditional covariance without a
separate empirical covariance between the conditional innovation and the
parent estimates. Where a joint person-level influence calculation is
implemented, as in the ML adjustment below, that dependence can be
included directly.

In these ordinary staged objects, `B` means $`C^\top A C`$, the part of
the current estimating-gradient covariance propagated from previous
estimates. This differs from the empirical score covariance also called
`B` in a one-stage sandwich. The result retained for the next stage is
the joint block
``` math
\begin{pmatrix}
 A & A K^\top\\
 K A & V_{\beta\beta}
\end{pmatrix}.
```
If only some previous coordinates appear in the new objective, only
their rows enter $`C`$. The package still carries the covariances
linking them to other retained coordinates. This allows a third stage to
use an earlier estimate again. A compatible stored joint block is
reused. For multiple source fits, blocks are matched by parameter label
and overlapping supplied entries must agree. Disjoint blocks with no
supplied cross-covariance enter the assembly with zero cross-block
entries. A joint source block is needed to represent dependence between
such sources.

As a sign check, consider a deterministic step minimizing
$`(\beta-2\alpha)^2/2`$. Here $`H=1`$, $`C=-2`$ and $`K=2`$. An earlier
variance of $`0.04`$ yields variance $`0.16`$ for $`\hat\beta`$ and
covariance $`0.08`$ between the two estimates. A conditional variance of
$`0.09`$ from a stochastic stage under the ordinary recursion would
bring the current variance to $`0.25`$.

### Classification-error adjustment with shared participants

With `lca(..., adjustment = "ml")`, each participant can contribute to
the measurement fit, to estimated classification probabilities, and to
the structural fit. The implementation uses their **joint person-level
contributions**. Both requested inference types use this calculation.

Let $`p_{rk}`$ be the fitted posterior probability of class $`k`$ for
response pattern $`r`$. Let $`a_{rj}`$ be its weight for assignment to
class $`j`$. For proportional assignment $`a_{rj}=p_{rj}`$, and for
modal assignment it is the indicator of the winning class. With pattern
frequencies $`w_r`$, the classification matrix has entries
``` math
D_{kj}=\frac{\sum_r w_r p_{rk}a_{rj}}{\sum_r w_r p_{rk}} .
```
Thus a row is conditional on the true latent class and a column
identifies the assigned class. To see the direct effect of frequency
variation, set $`m_k=\sum_r w_r p_{rk}`$. Holding the fitted posteriors
fixed, the change in $`D_{kj}`$ per additional observation of pattern
$`r`$ is $`p_{rk}(a_{rj}-D_{kj})/m_k`$. The graph also supplies the
change in $`D`$ through the fitted measurement parameters. The
structural fit uses reference logits $`\log D_{kj}-\log D_{k1}`$ for
$`j>1`$. For proportional assignment, the posterior also determines the
fractional structural likelihood weights, so their derivatives enter the
cross-stage sensitivity. Fractional contributions are first added within
each person.

Write $`L`$ for the matrix of person-level influences on the earlier
estimates and classification logits, and $`S`$ for the matrix of direct
structural log-likelihood scores. With the same cross-derivative
convention as above, the implementation computes
``` math
S_{\mathrm{eff}}=S-L C,\qquad
U=\big[\,L\ \ \ S_{\mathrm{eff}}P\,\big].
```
Each row $`U_i`$ is the influence per additional observation, so it
already carries the estimation-scale normalization. With frequency
weights $`w_i`$ and weighted mean $`\bar U`$, the joint covariance is
$`\sum_i w_i(U_i-\bar U)^\top(U_i-\bar U)`$. The off-diagonal blocks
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
