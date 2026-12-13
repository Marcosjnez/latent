# 

# Expectation–maximization for a hidden Markov model

This estimator inherits the scaled forward and backward passes of the
[observed HMM
estimator](https://marcosjnez.github.io/latent/articles/estimators/lhmm.md).
For trajectory \\q\\ of weight \\w_q\\, denote the initial distribution
by \\\pi_q\\, emission log vectors by \\\ell\_{qt}\\, and the transition
matrix used at visit \\t\\ by \\T_m\\. Matrix \\m\\ can be shared by
multiple intervals with the same transition design. Its rows are
destinations and its columns are origins.

### param

Before counts exist, `param`, `F`, `G` and `dG` use the ordinary HMM
calculations. For filtered state vector \\f\_{qt}\\, the prediction at
each visit is

\\ a\_{qt}=\begin{cases} \pi_q,&t=1,\\ T\_{m(q,t)} f\_{q,t-1},&t\>1.
\end{cases} \\

During a numerical M step the header reads trial probabilities and
emissions directly.

### observed_F

The forward pass supplies the trajectory log likelihood \\L_q\\. The
observed loss is

\\ F\_{\mathrm{obs}}=-\sum_q w_q L_q. \\

### observed_G

Using the [backward
pass](https://marcosjnez.github.io/latent/articles/estimators/lhmm.html#smooth),
write \\u\_{qt}\\ for its scaled likelihood vector and \\\gamma\_{qt}\\
for the state probabilities given the whole trajectory. Let \\\mathcal
I_m\\ contain all moves \\(q,t)\\ with \\t\>1\\ and \\m(q,t)=m\\.

\\ \begin{aligned} g^{\mathrm{obs}}\_{\pi_q}&=-w_q u\_{q1},\\
g^{\mathrm{obs}}\_{\ell\_{qt}}&=-w_q\gamma\_{qt},\\
g^{\mathrm{obs}}\_{T_m}&=-\sum\_{(q,t)\in\mathcal I_m}w_q\\u\_{qt}
f\_{q,t-1}^\top. \end{aligned} \\

### E

Let \\\Xi\_{qt}\\ contain the joint posterior probabilities for the
transition ending at visit \\t\\. Freeze three sets of expected counts.

\\ \begin{aligned} a_q&=w_q\gamma\_{q1},\\ s\_{qt}&=w_q\gamma\_{qt},\\
C_m&=\sum\_{(q,t)\in\mathcal I_m}w_q\Xi\_{qt}. \end{aligned} \\

The initial and transition counts are obtained by multiplying the
backward scores by their current probabilities. A one-visit trajectory
adds initial and state counts only. Counts for different matrix designs
remain separate.

### F

Use the Frobenius inner product \\\langle
A,B\rangle=\sum\_{ij}A\_{ij}B\_{ij}\\ and take logarithms entrywise.
With all counts fixed, the M-step loss is

\\ \begin{aligned} Q={}&-\sum_q a_q^\top\log\pi_q -\sum_m\langle
C_m,\log T_m\rangle\\ &-\sum\_{q,t}s\_{qt}^\top\ell\_{qt}. \end{aligned}
\\

### G

For any positive initial or transition probability \\p\\ with count
\\c\\, and for each emission log vector,

\\ g_p=-\frac{c}{p},\qquad g\_{\ell\_{qt}}=-s\_{qt}. \\

A zero-count term is skipped.

### dG

\\ \dot g_p=\frac{c\\\dot p}{p^2},\qquad \dot g\_{\ell\_{qt}}=0. \\

Curvature in emission parameters can still enter through upstream
transformations. Fixing expected counts is specific to the M step. The
observed likelihood changes its posteriors with the parameters.

### outcomes

The observed loss and total log likelihood use the trajectory weights.
The trajectory log likelihoods are unweighted. The matrix of filtered
state probabilities has one row per visit.

\\ \begin{aligned} \mathrm{loss}&=F\_{\mathrm{obs}},\qquad
\mathrm{loglik}=-F\_{\mathrm{obs}},\\ \mathrm{loglik\\case}\_q&=L_q,\\
\mathrm{filtered}\_{qt,i}&=\Pr(Z\_{qt}=i\mid y\_{q,1:t}). \end{aligned}
\\

Source file `src/estimators/lca/lhmmEM.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
