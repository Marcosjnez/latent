# 

# Standardized ordinal thresholds

Each raw threshold $`\kappa_k`$ belongs to an item. Write $`j=j(k)`$ for
that item, $`\mu_j`$ for its model-implied mean, and $`v_j=S_{jj}>0`$
for its model-implied variance. For this threshold put
$`a=\kappa_k-\mu_j`$ and $`s=v_j^{-1/2}`$. `transform` gives
$`\tau_k=as`$. Items may have different numbers of thresholds.

### Direction and gradient

Write $`b=-a/(2v_j^{3/2})`$. `dtransform` gives
``` math
\dot\tau_k=s(\dot\kappa_k-\dot\mu_j)+b\dot v_j.
```
This specifies row $`k`$ of `jacobian`. The three entries for
$`\kappa_k,\mu_j,S_{jj}`$ are $`(s,-s,b)`$, and all other entries
vanish.

For an incoming derivative $`g_k`$, `update_grad` adds $`g_k(s,-s,b)`$
to these three coordinates. Means and variances receive the sum over
thresholds belonging to their item. For `update_dgrad` use
``` math
\dot s=-\frac{\dot v_j}{2v_j^{3/2}},\qquad
\dot b=-\frac{\dot\kappa_k-\dot\mu_j}{2v_j^{3/2}}
+\frac{3a\dot v_j}{4v_j^{5/2}}.
```
The added directional gradient is
$`\dot g_k(s,-s,b)+g_k(\dot s,-\dot s,\dot b)`$. `outcomes` exposes
`tauhat` and the Jacobian.

Implementation in `src/transformations/tau_param.h`.
