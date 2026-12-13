# 

# Exponential likelihood in rate coordinates

This unregistered estimator prototype pairs each nonnegative observation
\\y\\ with a positive rate \\\lambda\\. An exponential waiting time has
expectation \\1/\lambda\\, so a larger rate implies a shorter expected
wait.

### param

`choose_exponential_loglik` takes the observation matrix and selected
parameter indices. The rates are reshaped to match the data. For each
cell `log_exponential` gives

\\ \ell(\lambda)=\log\lambda-\lambda y. \\

### F

\\ F=-\sum\_{i,j}\ell\_{ij}. \\

### G

The rate score from `dlog_exponential_lambda` and the loss gradient are

\\ s\_\lambda=\frac{1}{\lambda}-y,\qquad g\_\lambda=y-\frac{1}{\lambda}.
\\

`param` fills each block in column order and `G` packs its derivatives
in row order, which can permute derivatives of matrix-shaped inputs.

### dG

This method is missing from the prototype. The mathematical directional
change along \\\dot\lambda\\ is

\\ \dot g\_\lambda=\frac{\dot\lambda}{\lambda^2}. \\

The local Hessian is diagonal when every cell has its own rate.

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/exponential_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
