# 

# Beta likelihood in mean and precision

For a response \\0\<y\<1\\, this unregistered prototype describes a beta
density with mean \\0\<m\<1\\ and precision \\\phi\>0\\. Increasing
\\\phi\\ concentrates the density around \\m\\.

### param

Read the means first and the precisions second, one value per data cell.
The two shape parameters and their Jacobian are

\\ \begin{aligned} a&=m\phi,\\ b&=(1-m)\phi,\\
J&=\begin{pmatrix}\phi&m\\-\phi&1-m\end{pmatrix}. \end{aligned} \\

The helper `log_beta_mean` evaluates

\\ \begin{aligned}
\ell(m,\phi)&=\log\frac{\Gamma(\phi)}{\Gamma(a)\Gamma(b)}\\ &\quad
+(a-1)\log y\\ &\quad +(b-1)\log(1-y). \end{aligned} \\

### F

\\ F=-\sum\_{i,j}\ell\_{ij}. \\

### G

Let \\\psi\\ denote the digamma function. The two shape scores and the
loss gradient in mean and precision coordinates are

\\ \begin{aligned} s&=\begin{pmatrix} \psi(\phi)-\psi(a)+\log y\\
\psi(\phi)-\psi(b)+\log(1-y) \end{pmatrix},\\ g&=-J^\top s
=-\begin{pmatrix}\phi(s_1-s_2)\\m s_1+(1-m)s_2\end{pmatrix}.
\end{aligned} \\

The helpers `dlog_beta_mu` and `dlog_beta_phi` evaluate the components
of \\J^\top s\\. The prototype multiplies the two components of \\g\\ by
\\m(1-m)\\ and \\\phi\\, respectively. These factors correspond to
logit-mean and log-precision inputs.

However, `param` reads physical means and precisions directly and stores
them in local variables that hide the members subsequently used by `G`.
`param` fills each block in column order and `G` packs its derivatives
in row order, which can permute derivatives of matrix-shaped inputs. The
factory `choose_beta_mean_loglik` also names a different class from
`beta_loglik`.

### dG

This method is missing from the prototype. For \\h=(\dot
m,\dot\phi)^\top\\, the mathematical directional gradient in mean and
precision coordinates is

\\ \begin{aligned} \dot g&=-\dot J^\top s+J^\top H\_{ab}Jh,\\ \dot
J&=\begin{pmatrix}\dot\phi&\dot m\\-\dot\phi&-\dot m\end{pmatrix},\\
H\_{ab}&=\operatorname{diag}\big(\psi_1(a),\psi_1(b)\big)
-\psi_1(\phi)\mathbf{1}\mathbf{1}^\top. \end{aligned} \\

Here \\\psi_1\\ is the trigamma function and \\H\_{ab}\\ is the loss
Hessian in shape coordinates. The first term in \\\dot g\\ accounts for
the change in the map from means and precisions to shapes.

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/beta_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
