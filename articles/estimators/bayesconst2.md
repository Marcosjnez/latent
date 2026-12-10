# 

# Regularizing multinomial item probabilities

`src/estimators/lca/bayesconst2.h`

For one categorical item in one class, let $`p`$ be the vector of fitted
response probabilities and $`q`$ the reference probability vector
supplied by the setup. The ordinary setup repeats the marginal category
proportions across classes. A supplied fixed item block can provide
class-specific reference values.

### Penalty and derivatives

Given $`K`$ classes, `param` forms the vector of pseudo-counts
$`c=(\alpha/K)q`$. `F` adds the cross-entropy contribution

``` math
F=-\sum_j c_j\log p_j .
```

If $`\alpha>0`$ and all reference categories have positive mass, the
minimum over the probability simplex is $`p=q`$. Each category
contributes according to its reference frequency. For a direction
$`\dot p`$, `G` and `dG` use

``` math
g_j=-c_j/p_j,\qquad \dot g_j=c_j\,\dot p_j/p_j^2 .
```

The reference $`q`$ is held fixed in this header. The logarithm is
numerically truncated, while the derivative divisions require positive
fitted probabilities. `outcomes` names the scalar contribution
`penalty`.
