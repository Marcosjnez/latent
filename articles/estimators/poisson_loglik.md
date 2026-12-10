# 

# Poisson count likelihood

This registered estimator accepts one Poisson rate for every observed
count. The rates are **already on the mean scale**. If an earlier
transformation produces them from log rates, that transformation
propagates these derivatives to its inputs.

### Coordinates and loss

`choose_poisson_loglik` checks that each count is a finite nonnegative
integer, flattens the observation matrix column by column and
precomputes $`\sum_i\log\Gamma(y_i+1)`$. `param` selects the matching
rates $`\lambda_i`$. `F` sums the negative log likelihood,

``` math
F(\lambda)=\sum_i \bigl(\lambda_i-y_i\log\lambda_i+\log\Gamma(y_i+1)\bigr).
```

For $`y_i=0`$ the whole contribution is $`\lambda_i`$, including at
$`\lambda_i=0`$. A negative or nonfinite rate, or a zero rate for a
positive count, gives an infinite loss. The loss is on the total sample
scale.

### Gradient and curvature

In the interior, let $`\Lambda=\operatorname{diag}(\lambda)`$ and
$`\mathbf1`$ be a vector of ones. For a direction $`\dot\lambda`$, `G`
and `dG` accumulate

``` math
g=\mathbf1-\Lambda^{-1}y,\qquad
\dot g=\operatorname{diag}\!\left(y_i/\lambda_i^2\right)\dot\lambda .
```

At zero count, the implementation directly uses a gradient of one and a
curvature of zero. These derivatives also describe the right-hand
behavior at a zero rate. The negative of the local loss gradient gives
the log-likelihood score.

`outcomes` returns `loss` equal to $`F`$ and `loglik` equal to $`-F`$.
It exports no separate observation-level score or information matrix.
The inherited `observed_F` and `observed_G` call the same formulas and
`E` takes no action.

Source file `src/estimators/loglik/poisson_loglik.h`.
