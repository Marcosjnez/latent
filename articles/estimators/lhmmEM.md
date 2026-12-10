# 

# Expectation–maximization for a hidden Markov model

`src/estimators/lca/lhmmEM.h`

### Observed likelihood and expected counts

This estimator inherits the scaled forward and backward passes of the
[observed HMM
estimator](https://marcosjnez.github.io/latent/articles/estimators/lhmm.md).
For trajectory $`q`$ of weight $`w_q`$, denote the initial distribution
by $`\pi_q`$, emission log vectors by $`\ell_{qt}`$, and the transition
matrix used at visit $`t`$ by $`T_m`$. Matrix $`m`$ can be shared by
multiple intervals with the same transition design. Its rows are
destinations and its columns are origins.

The forward pass supplies the trajectory log likelihood $`L_q`$.
`observed_F` adds $`-\sum_qw_q L_q`$. `observed_G` uses the observed
backward scores. Before counts exist, `param`, `F`, `G` and `dG` use the
ordinary HMM calculations. During a numerical M step the header reads
trial probabilities and emissions directly.

Let $`\gamma_{qt}`$ be the posterior state probabilities using the whole
trajectory and let $`\Xi_{qt}`$ contain the joint posterior
probabilities for the transition ending at visit $`t`$. `E` freezes
three sets of expected counts,

``` math
a_q=w_q\gamma_{q1},\qquad
s_{qt}=w_q\gamma_{qt},\qquad
C_m=\sum_{(q,t):\,m(q,t)=m,\ t>1}w_q\Xi_{qt}.
```

The initial and transition counts are obtained by multiplying the
backward scores by their current probabilities. A one-visit trajectory
adds initial and state counts only. Counts for different matrix designs
remain separate.

### M-step objective and derivatives

Use the Frobenius inner product
$`\langle A,B\rangle=\sum_{ij}A_{ij}B_{ij}`$ and take logarithms
entrywise. With all counts fixed, `F` adds

``` math
Q=-\sum_q a_q^\top\log\pi_q
  -\sum_m\langle C_m,\log T_m\rangle
  -\sum_{q,t}s_{qt}^\top\ell_{qt}.
```

For any positive initial or transition probability $`p`$ with count
$`c`$, the `G` and `dG` contributions are

``` math
g_p=-c/p,\qquad \dot g_p=c\,\dot p/p^2 .
```

A zero-count term is skipped. For an emission log vector the gradient is
$`-s_{qt}`$ and its directional gradient is zero. Curvature in emission
parameters can still enter through upstream transformations. Fixing
expected counts is specific to the M step. The observed likelihood
changes its posteriors with the parameters.

The inherited `outcomes` reports the observed loss and log likelihood,
unweighted trajectory log likelihoods, and filtered state probabilities.
