# 

# Gaussian negative log likelihood

For \\n\\ observations on \\p\\ variables, let \\m\\ and \\S\\ be the
sample mean and covariance (with divisor \\n\\), and let \\\mu\\ and
\\M\\ be their model counterparts.

### param

\\ \begin{aligned} \delta&=m-\mu,\qquad K=M^{-1},\\
T&=S+\delta\delta^\top. \end{aligned} \\

\\T\\ is the second moment about the **model** mean. The sample
covariance need not be invertible. If the implied covariance fails the
positive-definiteness check, the header attempts an eigenvalue repair
with a lower bound of \\10^{-5}\\.

### F

\\ \begin{aligned} c&=\frac{n}{2},\\
F&=c\big\\p\log(2\pi)+\log\|M\|+\operatorname{tr}(KT)\big\\.
\end{aligned} \\

The multiplier depends on the sample size. The separate weight stored in
the setup does not multiply this loss.

### G

The gradients are with respect to the four **input blocks**. Retaining
derivatives with respect to the sample moments allows a preceding
estimation stage to contribute uncertainty.

\\ \begin{aligned} g_M&=c(K-KTK),\\ g_S&=cK,\\ g_m&=2cK\delta,\qquad
g\_\mu=-g_m. \end{aligned} \\

### dG

A dot denotes a change along the supplied direction. First compute

\\ \begin{aligned} \dot K&=-K\dot M K,\\ \dot\delta&=\dot m-\dot\mu,\\
\dot T&=\dot S+\dot\delta\delta^\top+\delta\dot\delta^\top.
\end{aligned} \\

The Hessian action is

\\ \begin{aligned} \dot g_M&=c(\dot K-\dot KTK-K\dot TK-KT\dot K),\\
\dot g_S&=c\dot K,\\ \dot g_m&=2c(\dot K\delta+K\dot\delta),\\ \dot
g\_\mu&=-\dot g_m. \end{aligned} \\

The derivatives use the working covariance, including after repair. They
do not differentiate the eigenvalue repair itself.

### outcomes

The fitted loss and log likelihood are reported together with the
covariance and mean residuals.

\\ \begin{aligned} \mathrm{loss}&=F, & \ell&=-F,\\ E&=S-M, & e&=\delta.
\end{aligned} \\

Source file `src/estimators/cfa/cfa_ml.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
