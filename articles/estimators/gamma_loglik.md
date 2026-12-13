# 

# Gamma likelihood in shape and rate

This unregistered prototype describes a gamma distribution for a
positive observation \\y\\. Its two positive parameters are shape \\a\\
and **rate** \\b\\, giving a mean of \\a/b\\.

### param

`choose_gamma_loglik` allocates a shape matrix and a rate matrix
matching the data. `param` reads the selected transformed coordinates in
two consecutive blocks, first shapes and then rates. For each cell,
`log_gamma_dist` computes

\\ \ell(a,b)=a\log b-\log\Gamma(a)+(a-1)\log y-by. \\

### F

\\ F=-\sum\_{i,j}\ell\_{ij}. \\

### G

With \\\psi\\ the digamma function, the two log-density helpers
`dlog_gamma_alpha` and `dlog_gamma_beta` give

\\ \begin{aligned} s_a&=\log b-\psi(a)+\log y,\\ s_b&=\frac{a}{b}-y.
\end{aligned} \\

The loss gradient in shape and rate coordinates is
\\g=-(s_a,s_b)^\top\\. The prototype instead forms the derivatives with
respect to *log* shape and *log* rate.

\\ g\_{\log a,\log b}=-\begin{pmatrix}a\\s_a\\ b\\s_b\end{pmatrix}. \\

The two methods assume different input coordinates. In addition, `param`
creates local shape and rate matrices that hide the members subsequently
read by `G`. `param` fills each block in column order and `G` packs its
derivatives in row order, which can permute derivatives of matrix-shaped
inputs.

### dG

This method is missing from the prototype. In physical coordinates the
mathematical directional gradient follows by multiplying by the observed
Hessian, with \\\psi_1\\ denoting the trigamma function.

\\ \dot g=\begin{pmatrix} \psi_1(a)&-1/b\\ -1/b&a/b^2
\end{pmatrix}\begin{pmatrix}\dot a\\\dot b\end{pmatrix}. \\

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/gamma_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
