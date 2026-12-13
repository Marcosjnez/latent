# 

# Conditional Gaussian discrepancy with observed predictors

The model has conditional mean \\a+Bx\\ and residual covariance \\M\\
for the \\p\\ outcomes. \\B\\ is the **implied outcome slope matrix**
produced upstream. The sample supplies outcome mean \\m\\, covariance
\\S\\, predictor mean \\\bar x\\, predictor covariance \\C\\, and
cross-covariance \\Y=S\_{yx}\\. The predictor quantities and \\Y\\ are
fixed within this header.

### param

\\ \begin{aligned} \delta&=m-a-B\bar x,\\ D&=Y-BC,\\
U&=S-BY^\top-YB^\top+BCB^\top,\\ T&=U+\delta\delta^\top. \end{aligned}
\\

\\U\\ is the sample covariance of the residuals obtained using the model
slopes. \\T\\ also accounts for the mean residual. Put \\K=M^{-1}\\ and
\\S\_\*=S-YC^+Y^\top\\, where \\C^+\\ is the Moore–Penrose inverse. The
explained part \\YC^+Y^\top\\ is cached in the setup. The saturated
reference is available if \\S\_\*\\ is positive definite and
\\n\>p+\operatorname{rank}(C)\\.

### F

With weight \\w\\, the discrepancy is

\\ \begin{aligned} F&=w\big\\\log\|M\|+\operatorname{tr}(KT)-b\big\\,\\
b&=\begin{cases} \log\|S\_\*\|+p&\text{with a reference},\\
0&\text{otherwise}. \end{cases} \end{aligned} \\

An invalid model covariance gives infinite loss and this header skips
the derivative contribution.

### G

Let \\A=S\_\*^{-1}\\ when the reference is available and \\A=0\\
otherwise.

\\ \begin{aligned} g_M&=w(K-KTK),\\ g_S&=w(K-A),\\ g_m&=2wK\delta,\qquad
g_a=-g_m,\\ g_B&=-2wKD-g_m\bar x^\top. \end{aligned} \\

The first term in \\g_B\\ uses predictor–residual covariance. Even when
that term vanishes, slopes can affect the fitted mean if \\\bar x\\ is
nonzero.

### dG

A dot denotes a change along the supplied direction. First compute

\\ \begin{aligned} \dot K&=-K\dot M K,\qquad \dot D=-\dot B C,\\
\dot\delta&=\dot m-\dot a-\dot B\bar x,\\ \dot T&=\dot S-\dot B
D^\top-D\dot B^\top +\dot\delta\delta^\top+\delta\dot\delta^\top.
\end{aligned} \\

The Hessian action is

\\ \begin{aligned} \dot g_M&=w(\dot K-\dot KTK-K\dot TK-KT\dot K),\\
\dot g_S&=w(\dot K+A\dot S A),\\ \dot g_m&=2w(\dot
K\delta+K\dot\delta),\\ \dot g_a&=-\dot g_m,\\ \dot g_B&=-2w(\dot K
D+K\dot D)-\dot g_m\bar x^\top. \end{aligned} \\

### outcomes

The estimator reports \\U-M\\, \\\delta\\ and the fitted Gaussian log
likelihood.

\\
\ell=-\frac{n}{2}\big\\p\log(2\pi)+\log\|M\|+\operatorname{tr}(KT)\big\\.
\\

It also reports saturated and independence references when defined. The
independence reference keeps unrestricted predictor slopes and uses the
diagonal of \\S\_\*\\ as its residual covariance. It needs positive
diagonal elements and \\n\>\operatorname{rank}(C)+1\\.

Source file `src/estimators/cfa/cfa_fml_x.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
