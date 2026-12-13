# 

# Normal-theory maximum-likelihood discrepancy

For one group or missingness pattern, let \\m,S\\ denote the sample mean
and covariance of its \\p\\ observed variables, and \\\mu,M\\ their
fitted values. The setup supplies the weight \\w\\ and the number of
cases \\n\\.

### param

The code symmetrizes the sample covariance, checks positive definiteness
and forms

\\ \begin{aligned} \delta&=m-\mu,\qquad K=M^{-1},\\
T&=S+\delta\delta^\top. \end{aligned} \\

If \\M\\ fails the check, the code attempts to repair its eigenvalues
with a floor of \\10^{-5}\\.

### F

For positive-definite \\S\\, the weighted discrepancy is

\\ F=w\big\\\log\|M\|+\operatorname{tr}(KT)-\log\|S\|-p\big\\. \\

The last two terms set the covariance discrepancy to zero when \\M=S\\.
If \\S\\ is singular or indefinite, the implementation drops both terms.
The model likelihood itself remains available.

### G

Let \\A=S^{-1}\\ when \\S\\ is positive definite, and set \\A=0\\ in the
other branch.

\\ \begin{aligned} g_M&=w(K-KTK),\\ g_S&=w(K-A),\\ g_m&=2wK\delta,\qquad
g\_\mu=-g_m. \end{aligned} \\

### dG

A dot denotes a change along the supplied direction. First compute

\\ \begin{aligned} \dot K&=-K\dot M K,\\ \dot\delta&=\dot m-\dot\mu,\\
\dot T&=\dot S+\dot\delta\delta^\top+\delta\dot\delta^\top.
\end{aligned} \\

The Hessian action is

\\ \begin{aligned} \dot g_M&=w(\dot K-\dot KTK-K\dot TK-KT\dot K),\\
\dot g_S&=w(\dot K+A\dot S A),\\ \dot g_m&=2w(\dot
K\delta+K\dot\delta),\\ \dot g\_\mu&=-\dot g_m. \end{aligned} \\

The derivatives use the working covariance, including after repair. They
do not differentiate the eigenvalue repair itself.

### outcomes

The estimator returns residuals \\S-M\\ and \\\delta\\. Its fitted
Gaussian log likelihood is

\\
\ell=-\frac{n}{2}\big\\p\log(2\pi)+\log\|M\|+\operatorname{tr}(KT)\big\\.
\\

The independence reference evaluates the fitted expression with identity
covariance, retaining the mean residual. The saturated reference sets
the covariance discrepancy to zero and reports

\\ \begin{aligned} F\_{\mathrm{sat}}&=w\delta^\top K\delta,\\
\ell\_{\mathrm{sat}}&=-\frac{n}{2}\big\\p\log(2\pi)+\log\|S\|+p\big\\.
\end{aligned} \\

Saturated quantities are unavailable when \\S\\ fails the
positive-definiteness check.

Source file `src/estimators/cfa/cfa_fml.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
