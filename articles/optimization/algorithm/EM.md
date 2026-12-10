# 

# Expectation–maximization

`src/optimization/algorithm/EM.h`

With `lca(..., control = list(opt = "em"))`, the model alternates
between estimating what is missing and refitting with that missing
information represented by expected counts. The missing quantity is a
class label for independent observations or a sequence of hidden states
for a longitudinal model.

### E step and M step

Let $`Y`$ denote the observations, $`Z`$ the hidden labels and
$`\theta_{\mathrm{old}}`$ the current estimates. The E step obtains the
posterior distribution of $`Z`$ given $`Y`$ at
$`\theta_{\mathrm{old}}`$. The M step seeks to reduce the expected
complete-data negative log likelihood

``` math
Q(\theta\mid\theta_{\mathrm{old}})
= -\mathrm E_{\theta_{\mathrm{old}}}
   \big[\log p_\theta(Y,Z)\mid Y\big].
```

The posterior stays fixed while $`\theta`$ varies in this expression. If
the model includes a penalty, its contribution is included in both the
M-step objective and the observed objective.

- In an [independent latent class
  model](https://marcosjnez.github.io/latent/articles/estimators/lcaEM.md),
  each case supplies posterior probabilities of membership in each
  class. For example, if two equally weighted cases give probabilities
  $`0.8`$ and $`0.4`$ for class one, they contribute an expected count
  of $`1.2`$ for that class. In an unpenalized model with only the
  mixing proportions to update, its M-step proportion is $`1.2/2=0.6`$.
- In a [hidden Markov
  model](https://marcosjnez.github.io/latent/articles/estimators/lhmmEM.md),
  a trajectory supplies posterior state probabilities at each visit and
  posterior probabilities of each pair of successive states. These
  provide expected counts for initial states, emissions and transitions.
  When a predictor changes the transition probabilities, contributions
  retain their transition-design indices.

The optimizer chosen by `mopt` numerically minimizes the frozen-count
objective. The available choices are [gradient
descent](https://marcosjnez.github.io/latent/articles/optimization/algorithm/gradient_descent.md),
[L-BFGS](https://marcosjnez.github.io/latent/articles/optimization/algorithm/lbfgs.md)
and
[Newton–CG](https://marcosjnez.github.io/latent/articles/optimization/algorithm/newton.md).
[`lca()`](https://marcosjnez.github.io/latent/articles/optimization/reference/lca.md)
defaults to gradient descent with `mstep_maxit = 30L` and
`mstep_eps = 1e-5`. The inner optimizer’s step rule and stopping
conditions apply on each M step.

### Monitoring the observed fit

After the M step, the driver recomputes the observed loss $`F`$ at the
updated estimates. It monitors

``` math
\delta=\frac{|F_{\mathrm{new}}-F_{\mathrm{old}}|}
                  {1+|F_{\mathrm{old}}|}.
```

If $`\delta`$ falls below the tolerance `eps`, a changed objective
satisfies the outer stopping rule. If the objective is exactly
unchanged, the inner optimizer must have reported convergence for this
rule to declare success. The test uses the magnitude of the change, so a
small increase and a small decrease of the same size give the same
$`\delta`$. `maxit` limits the number of outer iterations.

Finally the driver recomputes the gradient of the **observed**
objective. A nonfinite final loss or manifold gradient clears
convergence. An empty gradient or a root-mean-square manifold-gradient
component at most `eps` also establishes convergence. The scalar `ng` in
the optimizer result is the last $`\delta`$ for EM, while `rg` contains
the final observed manifold gradient.

### Fitting a two-state sequence

Here concentrations are observed repeatedly within each subject. The E
step averages over possible state sequences. The M step uses L-BFGS with
a Wolfe line search to update the model parameters.

``` r

library(latent)

set.seed(17)
fit <- lca(data = datasets::Indometh, nclasses = 2L, gaussian = "conc",
           id = "Subject", time = "time",
           control = list(opt = "em", mopt = "lbfgs", step = "wolfe",
                          rstarts = 1L, cores = 1L))
fit@Optim[c("iterations", "convergence", "ng")]
```

`iterations` counts the E/M cycles. Several L-BFGS iterations can occur
inside each one. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
