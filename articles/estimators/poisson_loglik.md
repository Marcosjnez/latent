# 

# Poisson count likelihood

This registered estimator accepts one Poisson rate for every observed
count. The rates are **already on the mean scale**. If an earlier
transformation produces them from log rates, that transformation
propagates these derivatives to its inputs.

### param

`choose_poisson_loglik` checks that each count is a finite nonnegative
integer and flattens the observation matrix column by column. The setup
precomputes the constant \\C\\ and `param` selects the matching rates
\\\lambda_i\\ from the transformed parameters \\z\\.

\\ C=\sum_i\log\Gamma(y_i+1),\qquad \lambda_i=z\_{j_i}. \\

### F

The negative log likelihood is on the total sample scale.

\\ F(\lambda)=\sum_i\big(\lambda_i-y_i\log\lambda_i\big)+C. \\

For \\y_i=0\\ the whole contribution is \\\lambda_i\\, including at
\\\lambda_i=0\\. A negative or nonfinite rate, or a zero rate for a
positive count, gives an infinite loss.

### G

In the interior, let \\\Lambda=\operatorname{diag}(\lambda)\\ and
\\\mathbf{1}\\ be a vector of ones.

\\ g=\mathbf{1}-\Lambda^{-1}y. \\

The negative of the local loss gradient gives the log-likelihood score.

### dG

For a rate direction \\\dot\lambda\\, the directional gradient is

\\ \dot
g=\operatorname{diag}\\\left(\frac{y_i}{\lambda_i^2}\right)\dot\lambda.
\\

At zero count, the implementation directly uses a gradient of one and a
curvature of zero. These derivatives also describe the right-hand
behavior at a zero rate.

### outcomes

\\ \mathrm{loss}=F,\qquad \mathrm{loglik}=-F. \\

The estimator exports no separate observation-level score or information
matrix. The inherited `observed_F` and `observed_G` call the same
formulas and `E` takes no action.

Source file `src/estimators/loglik/poisson_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
