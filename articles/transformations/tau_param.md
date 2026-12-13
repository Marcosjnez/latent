# 

# Standardized ordinal thresholds

Each raw threshold \\\kappa_k\\ belongs to an item. Write \\j=j(k)\\ for
that item, \\\mu_j\\ for its model-implied mean, and \\v_j=S\_{jj}\>0\\
for its model-implied variance. For this threshold put
\\a=\kappa_k-\mu_j\\ and \\s=v_j^{-1/2}\\. Items may have different
numbers of thresholds.

### transform

\\ \tau_k = as = \frac{\kappa_k-\mu_j}{\sqrt{v_j}}. \\

### update_grad

\\ \begin{aligned} b &= -\frac{a}{2v_j^{3/2}},\\ B_k &= g_k(s,-s,b).
\end{aligned} \\

For an incoming derivative \\g_k\\, add the three entries of \\B_k\\ to
the gradients at \\\kappa_k,\mu_j,S\_{jj}\\. Means and variances receive
the sum over thresholds belonging to their item.

### dtransforms

\\ \dot\tau_k = s(\dot\kappa_k-\dot\mu_j)+b\dot v_j. \\

### update_dgrad

\\ \begin{aligned} \dot s &= -\frac{\dot v_j}{2v_j^{3/2}},\\ \dot b &=
-\frac{\dot\kappa_k-\dot\mu_j}{2v_j^{3/2}} +\frac{3a\dot
v_j}{4v_j^{5/2}},\\ \dot B_k &= \dot g_k(s,-s,b)+g_k(\dot s,-\dot s,\dot
b). \end{aligned} \\

### jacobian

\\ \frac{\partial\tau_k}{\partial(\kappa_k,\mu_j,S\_{jj})} =
\begin{bmatrix}s & -s & b\end{bmatrix}. \\

All other entries of row \\k\\ vanish. `outcomes` exposes `tauhat` and
the Jacobian.

Implementation in `src/transformations/tau_param.h`.
