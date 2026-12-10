# 

# Observed-data likelihood for independent latent class observations

`src/estimators/lca/lca.h`

### Mixture likelihood

One row $`s`$ can represent an individual or a repeated response pattern
with weight $`w_s`$. Let $`\pi_s`$ contain its positive prior class
probabilities and let $`\ell_s`$ contain its log likelihood conditional
on each class. Transformations upstream calculate $`\pi_s`$ and
$`\ell_s`$. `param` combines the two vectors into the log joint
contributions $`\eta_s=\log\pi_s+\ell_s`$. It calculates

``` math
L_s=\log\sum_k\exp(\eta_{sk}),\qquad
\tau_{sk}=\exp(\eta_{sk}-L_s).
```

$`L_s`$ is the observed log likelihood for one row, and $`\tau_s`$ is
its posterior class distribution. The code subtracts the largest log
joint contribution before exponentiating, then adds it back after taking
the logarithm. `F` adds $`F=-\sum_s w_s L_s`$.

### Derivatives

Within one row, `G` adds the following gradient vectors. Products,
quotients and exponentials below act entry by entry, and $`\mathbf1`$ is
a vector of ones.

``` math
g_{\pi_s}=-w_s\exp(\ell_s-L_s\mathbf1),\qquad
g_{\ell_s}=-w_s\tau_s.
```

The first expression also equals $`-w_s\tau_s/\pi_s`$ in the interior.
For a direction in both inputs, `dG` uses

``` math
\begin{aligned}
\dot\eta_s&=\dot\pi_s/\pi_s+\dot\ell_s,&
\dot L_s&=\tau_s^\top\dot\eta_s,\\
\dot\tau_s&=\tau_s\odot(\dot\eta_s-\dot L_s\mathbf1),&
\dot g_{\ell_s}&=-w_s\dot\tau_s,\\
\dot g_{\pi_s}&=g_{\pi_s}\odot(\dot\ell_s-\dot L_s\mathbf1).
\end{aligned}
```

The posterior changes as the trial parameters change. That dependence
supplies the cross-derivatives between different classes even though
each class has its own conditional likelihood. `outcomes` returns the
weighted loss and log likelihood, the **unweighted** row log likelihoods
$`L_s`$, and the matrix of log posterior probabilities.
