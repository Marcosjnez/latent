# 

# The unregistered dbeta header

This header contains an unfinished class named `beta`. The
transformation factory does not register it. The expression in the file
is a Gaussian log density with a standard-deviation parameter. The name
of the file can therefore be misleading when reading the source. For
case \\i\\, indicator \\j\\ and class \\k\\ let \\r=y\_{ij}-\mu\_{jk}\\,
and write \\\sigma=\sigma\_{jk}\>0\\. The draft implements the value and
reverse gradient only. The last three formulas describe the derivatives
of the displayed value. Their corresponding methods have empty bodies.

### transform

\\ \ell\_{ijk} =
-\frac{r^2}{2\sigma^2}-\log\sigma-\frac{1}{2}\log(2\pi). \\

The draft constructs one contribution per observed combination and
initializes missing contributions to zero.

### update_grad

\\ \begin{aligned} a &= \frac{r}{\sigma^2},\qquad
b=\frac{r^2-\sigma^2}{\sigma^3},\\ (B\_\mu,B\_\sigma)\_{jk} &= \sum_i
G\_{ijk}(a,b). \end{aligned} \\

For an incoming gradient \\G\\ over this array, the sums include only
cases with an observed response to indicator \\j\\.

### dtransforms

\\ \dot\ell\_{ijk} = a\dot\mu\_{jk}+b\dot\sigma\_{jk}. \\

The draft does not compute this direction.

### update_dgrad

\\ \begin{aligned} \dot a &=
-\frac{\dot\mu\_{jk}}{\sigma^2}-\frac{2r\dot\sigma\_{jk}}{\sigma^3},\\
\dot b &= -\frac{2r\dot\mu\_{jk}}{\sigma^3}
+\frac{\sigma^2-3r^2}{\sigma^4}\dot\sigma\_{jk},\\ (\dot B\_\mu,\dot
B\_\sigma)\_{jk} &= \sum_i\left\\\dot G\_{ijk}(a,b)+G\_{ijk}(\dot a,\dot
b)\right\\. \end{aligned} \\

This directional gradient is also absent from the draft.

### jacobian

\\ \frac{\partial\ell\_{ijk}}{\partial(\mu\_{jk},\sigma\_{jk})} =
\begin{bmatrix} a & b \end{bmatrix}. \\

For each observed combination the Jacobian row would contain the two
scores before weighting by \\G\_{ijk}\\. The header does not construct
this matrix. Its `outcomes` routine also refers to unfinished constraint
quantities. The active univariate Gaussian transformation is described
in the [normal
vignette](https://marcosjnez.github.io/latent/articles/transformations/normal.md).

Implementation in `src/transformations/dbeta.h`.
