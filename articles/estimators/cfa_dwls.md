# 

# Diagonally weighted least squares for means and covariances

`src/estimators/cfa/cfa_dwls.h`

### What is compared?

Let $`S`$ and $`m`$ be the sample covariance and mean, and $`M`$ and
$`\mu`$ their model-implied counterparts. `param` forms $`E=S-M`$ and
$`e=m-\mu`$. $`W`$ has **one weight per matrix entry**. $`V`$ is the
diagonal matrix of mean weights. With group weight $`w`$, `F` adds

``` math
F=\frac w2\{\langle E,W\odot E\rangle+e^\top V e\}.
```

Here $`\odot`$ multiplies matching entries and
$`\langle A,B\rangle=\operatorname{tr}(A^\top B)`$. The covariance sum
covers the entire supplied matrix, including both copies of a symmetric
entry. Its weights determine their combined contribution.

### Derivatives and output

`G` adds $`g_S=w(W\odot E)`$, $`g_M=-g_S`$, $`g_m=wVe`$, and
$`g_\mu=-g_m`$. Hence an overpredicted mean contributes a positive
gradient to its fitted mean. For a direction in the four blocks, `dG`
adds

``` math
\dot g_S=w\{W\odot(\dot S-\dot M)\},\quad
\dot g_M=-\dot g_S,\quad
\dot g_m=wV(\dot m-\dot\mu),\quad
\dot g_\mu=-\dot g_m .
```

The weights stay fixed throughout this calculation. `outcomes` returns
$`E`$ and $`e`$. Its independence discrepancy is
$`\langle S_0,W\odot S_0\rangle/2`$, with $`S_0`$ equal to $`S`$ with
its diagonal set to zero. This reported reference omits the group
multiplier. The saturated discrepancy is zero. The log-likelihood output
positions contain zeros because the objective is a least-squares
discrepancy.
