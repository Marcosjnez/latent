# 

# Expectation–maximization for independent latent classes

For case or response pattern \\s\\, let \\\pi_s\\ be the vector of prior
class probabilities, \\\ell_s\\ the class-conditional log likelihoods,
and \\w_s\\ its weight.

### param

The log joint vector for pattern \\s\\ is

\\ \eta_s=\log\pi_s+\ell_s. \\

### observed_F

A shifted log-sum-exp gives the observed log likelihood and posterior
class probabilities for each row.

\\ \begin{aligned} L_s&=\log\sum_k\exp(\eta\_{sk}),\\
\tau\_{sk}&=\exp(\eta\_{sk}-L_s). \end{aligned} \\

The observed loss is

\\ F\_{\mathrm{obs}}=-\sum_s w_s L_s. \\

### observed_G

The derivatives of the observed loss use the current posterior, with
componentwise division.

\\ \begin{aligned} g^{\mathrm{obs}}\_{\pi_s}&=-w_s\tau_s/\pi_s,\\
g^{\mathrm{obs}}\_{\ell_s}&=-w_s\tau_s. \end{aligned} \\

### E

Save the posterior at iteration \\r\\ and freeze the weighted counts
throughout the next M step.

\\ c_s=w_s\tau_s^{(r)}. \\

Thus \\c\_{sk}\\ acts as the expected number of observations from
pattern \\s\\ assigned to class \\k\\.

### F

Using the trial probabilities and emission logs with the **frozen**
counts, the expected complete-data negative log likelihood is

\\ Q=-\sum_s c_s^\top(\log\pi_s+\ell_s). \\

### G

\\ g\_{\pi_s}=-c_s/\pi_s,\qquad g\_{\ell_s}=-c_s. \\

### dG

Because the counts stay fixed throughout the M step, the directional
gradients reduce to

\\ \dot g\_{\pi_s}=c_s\odot\dot\pi_s/\pi_s^2,\qquad \dot g\_{\ell_s}=0.
\\

The zero concerns the emission **log-likelihood coordinates**. A
nonlinear emission transformation can still contribute second
derivatives in its own parameters. The curvature for the observed
likelihood includes the changing posteriors, as shown for the [observed
latent class
estimator](https://marcosjnez.github.io/latent/articles/estimators/lca.md).

### outcomes

The loss and total log likelihood use the row weights. The individual
log likelihoods and log posterior probabilities are **unweighted**.

\\ \begin{aligned} \mathrm{loss}&=F\_{\mathrm{obs}},\qquad
\mathrm{loglik}=-F\_{\mathrm{obs}},\\ \mathrm{loglik\\case}\_s&=L_s,\\
\mathrm{logposterior}\_{sk}&=\eta\_{sk}-L_s. \end{aligned} \\

Source file `src/estimators/lca/lcaEM.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
