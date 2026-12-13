# 

# Weighted least squares for ordinal moments

For ordinal outcomes, the moments include associations \\S\\ and
thresholds \\\tau\\. With observed predictors they also include
standardized predictor slopes \\b\\. Association estimates can be
supplied upstream as polychoric correlations or predictor-adjusted Yule
associations. The estimator compares each sample moment to its fitted
counterpart, denoted by a hat.

### param

In the ordinary setup, \\S\\ is a full matrix. In the conditional setup,
\\S\\ is a column of unique residual correlations and each is weighted
once. The residuals are

\\ E=S-\widehat S,\qquad e=\tau-\widehat\tau,\qquad h=b-\widehat b. \\

All terms involving \\h\\ are omitted without predictors. Let \\W\\ have
the shape of \\S\\. Let \\V\\ and \\U\\ be the diagonal matrices of
threshold and slope weights, respectively.

### F

\\ F=\frac{w}{2}\big\\\langle E,W\odot E\rangle+e^\top V e+h^\top U
h\big\\. \\

Here \\w\\ is the group weight, \\\langle
A,B\rangle=\operatorname{tr}(A^\top B)\\ and \\\odot\\ is elementwise
multiplication. Unit weights give the corresponding ULS discrepancy in
the supplied representation.

### G

\\ \begin{aligned} g_S&=w(W\odot E),&g\_{\widehat S}&=-g_S,\\
g\_\tau&=wVe,&g\_{\widehat\tau}&=-g\_\tau,\\ g_b&=wUh,&g\_{\widehat
b}&=-g_b. \end{aligned} \\

### dG

Take the difference of the sample and fitted directions in each block.

\\ \begin{aligned} \dot E&=\dot S-\dot{\widehat S},&\dot
g_S&=w(W\odot\dot E),\\ \dot e&=\dot\tau-\dot{\widehat\tau},&\dot
g\_\tau&=wV\dot e,\\ \dot h&=\dot b-\dot{\widehat b},&\dot g_b&=wU\dot
h. \end{aligned} \\

The fitted blocks again take the negatives of these directional
gradients. This holds even when an upstream standardized threshold or
slope depends nonlinearly on the underlying model parameters.

### outcomes

The ordinary setup returns association and threshold residuals
separately. With predictors the estimator reassembles all residuals in
original sample order. The independence reference fits the thresholds
and slopes, setting off-diagonal associations to zero. Write \\S_0\\ for
the sample matrix with zero diagonal or the column of unique residual
correlations.

\\ F\_{\mathrm{indep}}=\frac{1}{2}\langle S_0,W\odot S_0\rangle,\qquad
F\_{\mathrm{sat}}=0. \\

The reported references omit \\w\\. The likelihood placeholders are
zero.

Source file `src/estimators/cfa/cfa_dwls_poly.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
