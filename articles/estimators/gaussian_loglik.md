# 

# Gaussian coefficient penalty

This registered estimator evaluates independent normal densities at
selected *coefficients*. A coefficient contributes more to the loss as
it moves further from its specified mean, measured in units of its
specified standard deviation. The data enter the scaling through a fixed
positive sample size \\N\\.

### param

Let \\b\\ collect the \\m\\ selected transformed parameters, \\\mu\\
their fixed centers and \\D=\operatorname{diag}(s_1,\ldots,s_m)\\ their
positive standard deviations. `choose_gaussian_loglik` flattens the
supplied matrices in column order, precomputes the inverse scales and
checks their dimensions. The standardized coefficients are

\\ z=D^{-1}(b-\mu). \\

### F

\\ F(b)=\frac{1}{N}\left\\\frac{1}{2}z^\top z+ \sum\_{j=1}^m\log
s_j+\frac{m}{2}\log(2\pi)\right\\. \\

### G

With centers and scales held fixed,

\\ g=\frac{D^{-1}z}{N}. \\

### dG

For a coefficient direction \\\dot b\\,

\\ \dot g=\frac{D^{-2}\dot b}{N}. \\

The local Hessian is therefore \\D^{-2}/N\\. For example, halving a
coefficient’s prior standard deviation multiplies its local curvature by
four. Both routines add entries at the selected transformed-parameter
indices so other contributions to the same parameters accumulate.

### outcomes

\\ \mathrm{penalty}=F(b). \\

The estimator exports no observation-level score matrix. Its inherited
`observed_F` and `observed_G` call the same loss and gradient, and its
inherited `E` requires no expectation step.

Source file `src/estimators/loglik/gaussian_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
