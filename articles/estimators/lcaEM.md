# 

# Expectation–maximization for independent latent classes

`src/estimators/lca/lcaEM.h`

### Observed likelihood and E step

For case or response pattern $`s`$, let $`\pi_s`$ be the vector of prior
class probabilities, $`\ell_s`$ the class-conditional log likelihoods,
and $`w_s`$ its weight. `param` stores the log joint vector
$`\eta_s=\log\pi_s+\ell_s`$. `observed_F` uses a shifted log-sum-exp to
obtain

``` math
L_s=\log\sum_k\exp(\eta_{sk}),\qquad
\tau_{sk}=\exp(\eta_{sk}-L_s),\qquad F_{\mathrm{obs}}=-\sum_s w_sL_s .
```

`observed_G` adds $`-w_s\tau_s/\pi_s`$ for the probabilities and
$`-w_s\tau_s`$ for the emission logs, with componentwise division. `E`
saves the current posterior $`\tau_s`$ and freezes $`c_s=w_s\tau_s`$ for
all trial points in the next M step. Thus $`c_{sk}`$ acts as the
expected number of observations from pattern $`s`$ assigned to class
$`k`$.

### What the M step differentiates

Using the trial probabilities and emission logs with the **frozen**
counts, `F` adds the expected complete-data negative log likelihood

``` math
Q=-\sum_s c_s^\top(\log\pi_s+\ell_s).
```

`G` adds $`g_{\pi_s}=-c_s/\pi_s`$ and $`g_{\ell_s}=-c_s`$. Because the
counts stay fixed throughout the M step, the directional gradients in
`dG` reduce to

``` math
\dot g_{\pi_s}=c_s\odot\dot\pi_s/\pi_s^2,\qquad
\dot g_{\ell_s}=0 .
```

The zero concerns the emission **log-likelihood coordinates**. A
nonlinear emission transformation can still contribute second
derivatives in its own parameters. The curvature for the observed
likelihood includes the changing posteriors, as shown for the [observed
latent class
estimator](https://marcosjnez.github.io/latent/articles/estimators/lca.md).
`outcomes` reports the observed loss and log likelihood, unweighted
$`L_s`$, and log posterior probabilities.
