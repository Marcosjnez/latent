# 

# Regularizing multinomial item probabilities

For one categorical item in one class, let \\p\\ be the vector of fitted
response probabilities and \\q\\ the reference probability vector
supplied by the setup. The ordinary setup repeats the marginal category
proportions across classes. A supplied fixed item block can provide
class-specific reference values.

### param

Given \\K\\ classes, the vector of pseudo-counts is

\\ c=\frac{\alpha}{K}q. \\

### F

The cross-entropy contribution is

\\ F=-\sum_j c_j\log p_j. \\

If \\\alpha\>0\\ and all reference categories have positive mass, the
minimum over the probability simplex is \\p=q\\. Each category
contributes according to its reference frequency.

### G

\\ g_j=-\frac{c_j}{p_j}. \\

### dG

The reference \\q\\ is held fixed along the direction \\\dot p\\.

\\ \dot g_j=\frac{c_j\\\dot p_j}{p_j^2}. \\

The logarithm is numerically truncated, while the derivative divisions
require positive fitted probabilities.

### outcomes

\\ \mathrm{penalty}=F. \\

Source file `src/estimators/lca/bayesconst2.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
