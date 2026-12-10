# 

# Weighted least squares for ordinal moments

`src/estimators/cfa/cfa_dwls_poly.h`

For ordinal outcomes, the moments include associations $`S`$ and
thresholds $`\tau`$. With observed predictors they also include
standardized predictor slopes $`b`$. Association estimates can be
supplied upstream as polychoric correlations or predictor-adjusted Yule
associations. The estimator compares each sample moment to its fitted
counterpart, denoted by a hat.

### Loss

`param` forms $`E=S-\widehat S`$, $`e=\tau-\widehat\tau`$, and, when
present, $`h=b-\widehat b`$. In the ordinary setup, $`S`$ is a full
matrix. In the conditional setup, $`S`$ is a column of unique residual
correlations and each is weighted once. Let $`W`$ have the shape of
$`S`$. Let $`V`$ and $`U`$ be the diagonal matrices of threshold and
slope weights, respectively. `F` adds

``` math
F=\frac w2\left\{\langle E,W\odot E\rangle+e^\top V e+h^\top U h\right\},
```

where $`w`$ is the group weight,
$`\langle A,B\rangle=\operatorname{tr}(A^\top B)`$ and $`\odot`$ is
elementwise multiplication. The last term is absent without predictors.
Unit weights give the corresponding ULS discrepancy in the supplied
representation.

### Derivatives and output

`G` adds $`g_S=w(W\odot E)`$, $`g_\tau=wVe`$, and $`g_b=wUh`$ when
slopes are present. For each fitted counterpart the gradient is the
negative of its sample gradient. `dG` uses the residual directions

``` math
\dot E=\dot S-\dot{\widehat S},\qquad
\dot e=\dot\tau-\dot{\widehat\tau},\qquad
\dot h=\dot b-\dot{\widehat b}.
```

The directional gradients for the sample blocks are $`w(W\odot\dot E)`$,
$`wV\dot e`$ and $`wU\dot h`$. The fitted blocks again take their
negatives. Differentiating in these moment coordinates is simple even
when an upstream standardized threshold or slope depends nonlinearly on
the underlying model parameters.

`outcomes` returns association and threshold residuals separately in the
ordinary setup. With predictors it reassembles all residuals in original
sample order. The independence reference fits the thresholds and slopes,
setting off-diagonal associations to zero. Its reported loss is one half
the weighted sum of squared sample off-diagonal associations, without
$`w`$. The saturated loss and likelihood placeholders are zero.
