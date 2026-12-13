# 

# Weighted least squares for conditional moments

With observed predictors, the sample statistics are collected into a
vector \\s\\. Typical entries are intercepts, predictor slopes and
unique residual covariance entries. The fitted vector \\t\\ follows
**exactly the same order**. Upstream transformations supply these
quantities. Each residual covariance appears once.

### param

Let \\v\\ contain the supplied nonnegative weights. The header caches
the weighted residual \\Wr\\.

\\ r=s-t,\qquad W=\operatorname{diag}(v). \\

### F

Given the positive group weight \\w\\, the discrepancy is

\\ F=\frac{w}{2}r^\top W r. \\

With all \\v_i=1\\ the same estimator implements unweighted least
squares.

### G

\\ g_s=wWr,\qquad g_t=-g_s. \\

### dG

For directions \\\dot s,\dot t\\, the Hessian action is

\\ \dot g_s=wW(\dot s-\dot t),\qquad \dot g_t=-\dot g_s. \\

For example, increasing one model slope while holding its sample
counterpart fixed increases the gradient for that model slope by its
weight times the change (including \\w\\).

### outcomes

The residuals \\r\\ follow the sample-moment order. The independence
model retains free slopes and diagonal residual covariance. If \\I\\
indexes the off-diagonal residual covariances, the reference
discrepancies are

\\ F\_{\mathrm{indep}}=\frac{1}{2}s_I^\top W\_{II}s_I,\qquad
F\_{\mathrm{sat}}=0. \\

The reported references omit the group weight. The likelihood
placeholders are zero.

Source file `src/estimators/cfa/cfa_dwls_x.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
