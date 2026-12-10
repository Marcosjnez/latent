# 

# Weighted least squares for conditional moments

`src/estimators/cfa/cfa_dwls_x.h`

With observed predictors, the sample statistics are collected into a
vector $`s`$. Typical entries are intercepts, predictor slopes and
unique residual covariance entries. The fitted vector $`t`$ follows
**exactly the same order**. Upstream transformations supply these
quantities. Each residual covariance appears once.

### Loss, gradient and curvature

In `param`, let $`r=s-t`$ and $`W=\operatorname{diag}(v)`$, where $`v`$
contains the supplied nonnegative weights. The header caches $`Wr`$.
Given the positive group weight $`w`$, `F` and `G` implement

``` math
F=\tfrac w2 r^\top W r,\qquad
g_s=wWr,\qquad g_t=-wWr .
```

With all $`v_i=1`$ the same estimator implements unweighted least
squares. The Hessian action in `dG`, for directions $`\dot s,\dot t`$,
is

``` math
\dot g_s=wW(\dot s-\dot t),\qquad \dot g_t=-\dot g_s .
```

For example, increasing one model slope while holding its sample
counterpart fixed increases the gradient for that model slope by its
weight times the change (including $`w`$).

### Reported quantities

`outcomes` returns $`r`$ in sample-moment order. The independence model
retains free slopes and diagonal residual covariance. If $`I`$ indexes
the off-diagonal residual covariances, its reference discrepancy is
$`s_I^\top W_{II}s_I/2`$. This reported reference omits the group
weight. The saturated discrepancy and likelihood placeholders are zero.
