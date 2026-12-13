# 

# Observed-data likelihood for independent latent class observations

One row \\s\\ can represent an individual or a repeated response pattern
with weight \\w_s\\. Let \\\pi_s\\ contain its positive prior class
probabilities and let \\\ell_s\\ contain its log likelihood conditional
on each class. Transformations upstream calculate \\\pi_s\\ and
\\\ell_s\\.

### param

The log joint contributions, observed log likelihood and posterior class
probabilities for one row are

\\ \begin{aligned} \eta_s&=\log\pi_s+\ell_s,\\
L_s&=\log\sum_k\exp(\eta\_{sk}),\\ \tau\_{sk}&=\exp(\eta\_{sk}-L_s).
\end{aligned} \\

The code subtracts the largest log joint contribution before
exponentiating, then adds it back after taking the logarithm.

### F

\\ F=-\sum_s w_s L_s. \\

### G

Within one row the exponentials and quotients act entry by entry, and
\\\mathbf{1}\\ is a vector of ones.

\\ \begin{aligned} g\_{\pi_s}&=-w_s\exp(\ell_s-L_s\mathbf{1}),\\
g\_{\ell_s}&=-w_s\tau_s. \end{aligned} \\

The first expression also equals \\-w_s\tau_s/\pi_s\\ in the interior.

### dG

For a direction in both inputs, first differentiate the log joint
contributions and the posterior.

\\ \begin{aligned} \dot\eta_s&=\dot\pi_s/\pi_s+\dot\ell_s,\\ \dot
L_s&=\tau_s^\top\dot\eta_s,\\ \dot\tau_s&=\tau_s\odot(\dot\eta_s-\dot
L_s\mathbf{1}). \end{aligned} \\

The directional gradients are

\\ \begin{aligned} \dot g\_{\pi_s}&=g\_{\pi_s}\odot(\dot\ell_s-\dot
L_s\mathbf{1}),\\ \dot g\_{\ell_s}&=-w_s\dot\tau_s. \end{aligned} \\

The posterior changes as the trial parameters change. That dependence
supplies the cross-derivatives between different classes even though
each class has its own conditional likelihood.

### outcomes

The loss and total log likelihood use the row weights. The individual
log likelihoods and log posterior probabilities are **unweighted**.

\\ \begin{aligned} \mathrm{loss}&=F,\qquad \mathrm{loglik}=-F,\\
\mathrm{loglik\\case}\_s&=L_s,\\
\mathrm{logposterior}\_{sk}&=\eta\_{sk}-L_s. \end{aligned} \\

Source file `src/estimators/lca/lca.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
