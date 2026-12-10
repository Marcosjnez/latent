# 

# Binomial likelihood in logit coordinates

This header is an unregistered estimator prototype. Its natural input is
the logit of the success probability for each observed binomial count.

### Loss and score

`choose_binomial_loglik` supplies matching success-count and trial-count
matrices. For one cell, write $`y`$ for its successes, $`n`$ for its
trials and $`\eta`$ for its logit. `param` constructs
$`p=(1+\exp(-\eta))^{-1}`$. The function `log_binom` evaluates

``` math
\ell=\log {n\choose y}+y\log p+(n-y)\log(1-p).
```

`F` adds $`-\sum\ell`$ across cells and `outcomes` stores $`\sum\ell`$
as its single scalar. `dlog_binom` gives the probability-scale score
$`s_p=y/p-(n-y)/(1-p)`$. Since $`dp/d\eta=p(1-p)`$, the per-cell loss
gradient used by `G` simplifies to

``` math
g_\eta=-s_p\,p(1-p)=np-y .
```

An observed success count above its fitted expectation thus gives a
negative loss gradient and favors increasing the logit.

### Curvature and implementation status

Differentiating the cell gradient along $`\dot\eta`$ gives
$`\dot g_\eta=np(1-p)\dot\eta`$. With one separate logit per cell, this
corresponds to a diagonal local Hessian. The prototype omits the
required `dG` method and exports no score or information matrix. Its
`param` reads the logits in column order, while `G` writes the cells row
by row. For a genuine matrix, these orderings can attach a derivative to
the wrong parameter.

Source file `src/estimators/loglik/binomial_loglik.h`.
