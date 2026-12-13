# 

# Regularizing class membership probabilities

Suppose a latent class model has \\K\\ classes and \\U\\ distinct
predictor patterns. For a given pattern let \\\pi\\ be its vector of
class probabilities. The R setup adds one instance of this penalty for
each distinct pattern, giving each the same weight regardless of
frequency.

### param

Read \\\pi\\ and set the common pseudo-count for each class and
predictor pattern.

\\ c=\frac{\alpha}{KU}. \\

### F

\\ F=-c\sum\_{k=1}^K\log\pi_k. \\

Across all patterns, the pseudo-counts sum to \\\alpha\\. A positive
\\\alpha\\ discourages probabilities approaching zero.

### G

\\ g_k=-\frac{c}{\pi_k}. \\

These are derivatives with respect to the probabilities themselves. A
transformation that produces probabilities from logits supplies the next
part of the chain rule.

### dG

For a direction \\\dot\pi\\ at an interior point,

\\ \dot g_k=\frac{c\\\dot\pi_k}{\pi_k^2}. \\

The logarithm is numerically truncated in the implementation, while the
derivative divisions require positive probabilities.

### outcomes

\\ \mathrm{penalty}=F. \\

Source file `src/estimators/lca/bayesconst1.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
