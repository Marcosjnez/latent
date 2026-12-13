# 

# Binomial likelihood in logit coordinates

This header is an unregistered estimator prototype. Its natural input is
the logit of the success probability for each observed binomial count.

### param

`choose_binomial_loglik` supplies matching success-count and trial-count
matrices. For one cell, write \\y\\ for its successes, \\n\\ for its
trials and \\\eta\\ for its logit. The success probability is

\\ p=\frac{1}{1+\exp(-\eta)}. \\

### F

The function `log_binom` evaluates the log probability in each cell. The
loss sums their negatives.

\\ \begin{aligned} \ell&=\log\binom{n}{y}+y\log p+(n-y)\log(1-p),\\
F&=-\sum\_{i,j}\ell\_{ij}. \end{aligned} \\

### G

The helper `dlog_binom` gives the probability-scale score \\s_p\\. Since
\\dp/d\eta=p(1-p)\\, the per-cell loss gradient simplifies to

\\ \begin{aligned} s_p&=\frac{y}{p}-\frac{n-y}{1-p},\\
g\_\eta&=-s_p\\p(1-p)=np-y. \end{aligned} \\

An observed success count above its fitted expectation thus gives a
negative loss gradient and favors increasing the logit. `param` fills
each block in column order and `G` packs its derivatives in row order,
which can permute derivatives of matrix-shaped inputs.

### dG

This method is missing from the prototype. Differentiating the cell
gradient along \\\dot\eta\\ gives

\\ \dot g\_\eta=np(1-p)\dot\eta. \\

With one separate logit per cell, this corresponds to a diagonal local
Hessian.

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/binomial_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
