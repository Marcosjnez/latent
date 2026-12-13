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
\\t\\](https://marcosjnez.github.io/latent/articles/estimators/t_loglik.md)
and
[Weibull](https://marcosjnez.github.io/latent/articles/estimators/weibull_loglik.md)
headers. Their pages distinguish the implemented expressions from
missing methods or coordinate inconsistencies. Selecting an estimator by
name uses the factory in `src/estimators/estimators.h`, which does not
register these eight names.

### param

Each term \\f_j\\ reads its own inputs \\z_j\\ from the vector \\z\\ of
available model quantities. Write \\P_j\\ for the matrix selecting those
entries, in the order used by the term.

\\ z_j=P_j z,\qquad \dot z_j=P_j\dot z. \\

A dot denotes a change along the specified direction. The individual
pages keep matrix inputs and their gradients in their original shapes.
When a vector is needed, entries are read column by column.

### F

The product estimator clears the scalar loss and adds the individual
contributions.

\\ F(z)=\sum_j f_j(z_j). \\

### G

Each term adds its gradient to the corresponding entries of the gradient
vector. If two terms use the same parameter, both contributions enter
its derivative.

\\ g=\sum_j P_j^\top \nabla f_j(z_j). \\

### dG

Changing several input blocks together gives the following directional
gradient.

\\ \dot g=\sum_j P_j^\top \nabla^2 f_j(z_j)\\\dot z_j. \\

Both derivative methods clear their respective buffers before the first
contribution. A transformation shared by two penalties needs only one
reverse pass after their contributions have been added.

### E

By default, this method does nothing. In an EM fit, it freezes the
posterior weights at the current parameter estimates. For example, for
case \\i\\ of weight \\w_i\\ and class \\k\\, the expected count is

\\ c\_{ik}=w_i\\\Pr(Z_i=k\mid y_i,\theta^{(r)}). \\

The M step keeps these counts fixed as it varies the trial parameters.

### observed_F

For ordinary terms, this method calls `F`. The EM estimators use the
observed-data likelihood to monitor the fit. For a latent class model,
the observed loss is

\\ F\_{\mathrm{obs}}=-\sum_i w_i\log\sum_k p(y_i,Z_i=k). \\

### observed_G

For ordinary terms, this method calls `G`. For EM terms it
differentiates the observed loss at the current parameters. In the
latent class example this gives

\\ \begin{aligned} \tau\_{ik}&=\Pr(Z_i=k\mid y_i),\\
g\_{\mathrm{obs}}&=-\sum\_{i,k} w_i\tau\_{ik}\\\nabla_z\log
p(y_i,Z_i=k). \end{aligned} \\

### outcomes

Each estimator supplies its own diagnostic quantities. For example, a
likelihood term with an unscaled negative log likelihood returns

\\ \mathrm{loss}=F,\qquad \mathrm{loglik}=-F. \\

[Overall optimization
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md) ·
[Information and standard
errors](https://marcosjnez.github.io/latent/articles/pipeline.html#standard-errors).
