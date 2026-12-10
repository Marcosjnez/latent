# 

# Regularizing class membership probabilities

`src/estimators/lca/bayesconst1.h`

Suppose a latent class model has $`K`$ classes and $`U`$ distinct
predictor patterns. For a given pattern let $`\pi`$ be its vector of
class probabilities. The R setup adds one instance of this penalty for
each distinct pattern, giving each the same weight regardless of
frequency.

### Penalty and derivatives

`param` reads $`\pi`$ and sets the common pseudo-count
$`c=\alpha/(KU)`$. `F` adds

``` math
F=-c\sum_{k=1}^K\log\pi_k .
```

Across all patterns, the pseudo-counts sum to $`\alpha`$. A positive
$`\alpha`$ discourages probabilities approaching zero. At an interior
point, `G` and `dG` evaluate

``` math
g_k=-c/\pi_k,\qquad
\dot g_k=c\,\dot\pi_k/\pi_k^2 .
```

These are derivatives with respect to the probabilities themselves. A
transformation that produces probabilities from logits supplies the next
part of the chain rule. The logarithm is numerically truncated in the
implementation, while the derivative divisions require positive
probabilities. `outcomes` returns the scalar contribution under the name
`penalty`.
