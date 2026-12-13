# 

# Standardizing a covariance matrix

Let \\S\\ have positive diagonal \\s=\operatorname{diag}(S)\\. The fixed
target variances \\v\\ default to ones, giving correlations. Vector
division and square roots here act entry by entry.

### transform

\\ D = \operatorname{Diag}\left(\sqrt{\frac{v}{s}}\right),\qquad R =
DSD. \\

The implementation sets the diagonal of \\R\\ to \\v\\ exactly.

### update_grad

\\ \begin{aligned} M &= G\odot R,\\ w &= (M+M^\top)\mathbf{1},\\ B &=
DGD-\operatorname{Diag}\left(\frac{w}{2s}\right). \end{aligned} \\

Here \\B\\ is the contribution to the gradient at \\S\\. In the incoming
gradient matrices \\G,\dot G\\, set fixed diagonal entries and earlier
occurrences of shared output indices to zero.

### dtransforms

Let \\t=\dot s/(2s)\\ and \\T=\operatorname{Diag}(t)\\. Then

\\ \begin{aligned} \dot D &= -TD,\\ \dot R &= D\dot S D-TR-RT,\\
\operatorname{diag}(\dot R) &= 0. \end{aligned} \\

The first term of \\\dot R\\ scales the changed covariance itself. The
other two terms account for its two changed standard deviations.

### update_dgrad

\\ \begin{aligned} \dot M &= \dot G\odot R+G\odot\dot R,\\ \dot w &=
(\dot M+\dot M^\top)\mathbf{1},\\ \dot B &= \dot D GD+D\dot G D+DG\dot
D\\ &\quad -\operatorname{Diag}\left(\frac{\dot w-2t\odot w}{2s}\right).
\end{aligned} \\

### jacobian

A diagonal output has a zero Jacobian row. Row \\(i,j)\\, \\i\ne j\\,
has at most three nonzero entries,

\\ \begin{aligned} \frac{\partial R\_{ij}}{\partial S\_{ij}} &=
D\_{ii}D\_{jj},\\ \frac{\partial R\_{ij}}{\partial S\_{ii}} &=
-\frac{R\_{ij}}{2s_i},\\ \frac{\partial R\_{ij}}{\partial S\_{jj}} &=
-\frac{R\_{ij}}{2s_j}. \end{aligned} \\

`outcomes` supplies no additional result.

Implementation in `src/transformations/cov2cor.h`.
