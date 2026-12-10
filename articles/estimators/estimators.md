# 

# Estimators and their contributions to the loss

An estimator reads one or more parameter structures produced by the
model and contributes one scalar to the objective. A likelihood term, an
identification penalty and a rotation criterion can all use this
interface. The loss is defined on the estimator’s own inputs. The
[transformation
layer](https://marcosjnez.github.io/latent/articles/transformations/transformations.md)
carries its derivatives back to the parameters that the optimizer
changes.

### Covariance and regression models

| Aim | Components |
|----|----|
| Gaussian CFA likelihood or discrepancy | [Gaussian likelihood](https://marcosjnez.github.io/latent/articles/estimators/cfa_ml.md), [normal-theory discrepancy](https://marcosjnez.github.io/latent/articles/estimators/cfa_fml.md), [conditional discrepancy with observed predictors](https://marcosjnez.github.io/latent/articles/estimators/cfa_fml_x.md) |
| Fit moments by least squares | [Means and covariances](https://marcosjnez.github.io/latent/articles/estimators/cfa_dwls.md), [conditional moments](https://marcosjnez.github.io/latent/articles/estimators/cfa_dwls_x.md), [ordinal moments](https://marcosjnez.github.io/latent/articles/estimators/cfa_dwls_poly.md) |
| Estimate ordinal association or fit a regression | [Polychoric pairwise likelihood](https://marcosjnez.github.io/latent/articles/estimators/polycor.md), [linear least squares](https://marcosjnez.github.io/latent/articles/estimators/lreg.md) |
| Penalize poorly conditioned covariances | [Log determinant relative to the average eigenvalue](https://marcosjnez.github.io/latent/articles/estimators/logdetmat.md), [correlation log determinant](https://marcosjnez.github.io/latent/articles/estimators/logdetR.md) |

### Classes, sequences and distributions

| Aim | Components |
|----|----|
| Independent latent classes | [Observed likelihood](https://marcosjnez.github.io/latent/articles/estimators/lca.md), [EM criterion](https://marcosjnez.github.io/latent/articles/estimators/lcaEM.md) |
| Hidden Markov models | [Observed sequence likelihood](https://marcosjnez.github.io/latent/articles/estimators/lhmm.md), [EM criterion](https://marcosjnez.github.io/latent/articles/estimators/lhmmEM.md) |
| Regularize latent class parameters | [Class membership](https://marcosjnez.github.io/latent/articles/estimators/bayesconst1.md), [multinomial item probabilities](https://marcosjnez.github.io/latent/articles/estimators/bayesconst2.md), [Gaussian variances](https://marcosjnez.github.io/latent/articles/estimators/bayesconst3.md), [Gaussian covariances](https://marcosjnez.github.io/latent/articles/estimators/bayesconst4.md) |
| Other registered criteria | [Gaussian coefficient penalty](https://marcosjnez.github.io/latent/articles/estimators/gaussian_loglik.md), [Poisson count likelihood](https://marcosjnez.github.io/latent/articles/estimators/poisson_loglik.md), [power penalties](https://marcosjnez.github.io/latent/articles/estimators/ridge.md) |

### Factor rotation

| Aim | Components |
|----|----|
| Encourage simple structure | [Crawford–Ferguson](https://marcosjnez.github.io/latent/articles/estimators/cf.md), [oblimin](https://marcosjnez.github.io/latent/articles/estimators/oblimin.md), [geomin](https://marcosjnez.github.io/latent/articles/estimators/geomin.md), [smooth absolute loadings](https://marcosjnez.github.io/latent/articles/estimators/lclf.md) |
| Optimize quartic criteria | [Varimax](https://marcosjnez.github.io/latent/articles/estimators/varimax.md), [varimin](https://marcosjnez.github.io/latent/articles/estimators/varimin.md) |
| Approach a specified target | [Loading target](https://marcosjnez.github.io/latent/articles/estimators/target.md), [loading and factor-association targets](https://marcosjnez.github.io/latent/articles/estimators/xtarget.md) |

### Density headers outside the compiled registry

The source also contains
[beta](https://marcosjnez.github.io/latent/articles/estimators/beta_loglik.md),
[binomial](https://marcosjnez.github.io/latent/articles/estimators/binomial_loglik.md),
[exponential](https://marcosjnez.github.io/latent/articles/estimators/exponential_loglik.md),
[gamma](https://marcosjnez.github.io/latent/articles/estimators/gamma_loglik.md),
[Laplace](https://marcosjnez.github.io/latent/articles/estimators/laplace_loglik.md),
[Gaussian
copula](https://marcosjnez.github.io/latent/articles/estimators/normcopula_loglik.md),
[Student
$`t`$](https://marcosjnez.github.io/latent/articles/estimators/t_loglik.md)
and
[Weibull](https://marcosjnez.github.io/latent/articles/estimators/weibull_loglik.md)
headers. Their pages distinguish the implemented expressions from
missing methods or coordinate inconsistencies. Selecting an estimator by
name uses the factory in `src/estimators/estimators.h`, which does not
register these eight names.

### The common methods

For a term $`f(z)`$, `param` reads its current inputs and caches
quantities reused by the other methods. `F` contributes $`f(z)`$, `G`
adds $`\nabla_z f`$, and `dG` adds the directional derivative
$`D(\nabla_z f)[\dot z]`$. If $`z`$ contains several matrices, this last
expression includes the effect of changes in each of them. Individual
pages use dots for directions, and write gradients in the shapes of the
corresponding inputs wherever possible.

At the product level `F` clears the scalar and sums all terms. `G` and
`dG` clear their respective buffers before adding the estimator
contributions into shared coordinates. Thus the loss $`\sum_j f_j`$ and
its derivatives accumulate consistently. A transformation shared by two
penalties needs only one reverse pass after their contributions have
been added.

The default `E` method does nothing, and `observed_F` and `observed_G`
delegate to `F` and `G`. The EM estimators specialize these operations
to distinguish the posterior calculated at the previous parameters, the
criterion used in the M step and the observed-data likelihood used to
monitor the fit. `outcomes` gathers the diagnostic quantities supplied
by each component. [Overall optimization
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md) ·
[Information and standard
errors](https://marcosjnez.github.io/latent/articles/vcov.md).
