# 

# Exponential likelihood in rate coordinates

This unregistered estimator prototype pairs each nonnegative observation
$`y`$ with a positive rate $`\lambda`$. An exponential waiting time has
expectation $`1/\lambda`$, so a larger rate implies a shorter expected
wait.

### Loss and derivatives

`choose_exponential_loglik` takes the observation matrix and selected
parameter indices. `param` reshapes the selected rates to match the
data. `log_exponential` and `dlog_exponential_lambda` give the cell log
density and its rate score,

``` math
\ell(\lambda)=\log\lambda-\lambda y,\qquad
s_\lambda=\frac{1}{\lambda}-y .
```

`F` adds $`-\sum\ell`$ and `outcomes` stores the unscaled sum
$`\sum\ell`$. The loss gradient used by `G` and its mathematical
directional change along $`\dot\lambda`$ are

``` math
g_\lambda=y-\lambda^{-1},\qquad
\dot g_\lambda=\lambda^{-2}\dot\lambda .
```

The mathematical local Hessian is diagonal when every cell has its own
rate. The prototype supplies the gradient but omits `dG` and exports no
information or observation-level score matrix. The rate matrix is filled
by columns in `param`. `G` packs its derivatives by rows, which can
permute the derivatives when both matrix dimensions exceed one.

Source file `src/estimators/loglik/exponential_loglik.h`.
