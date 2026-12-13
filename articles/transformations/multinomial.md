# 

# Categorical indicator log probabilities

For indicator \\j\\, let \\P_j\\ have response categories in rows and
classes in columns. Let \\M_j\\ be the case-by-category indicator matrix
for the observed responses. A missing response has a row of zeros. The
following matrix equations express the implementation’s direct lookups
by observed category. Write \\L_0\\ for the running case-by-class log
densities. Logarithms and divisions here act entry by entry.

### transform

\\ L = L_0+\sum_j M_j\log P_j. \\

Each observed item adds the log probability of its response category in
each class. The value routine uses a truncated logarithm. The derivative
routines use reciprocals of the probabilities and require positive
probabilities for the observed categories.

### update_grad

\\ B_j = \frac{M_j^\top G}{P_j}. \\

For the incoming gradient \\G\\ at \\L\\, add \\B_j\\ to the gradient of
\\P_j\\. The running log density has the identity derivative. The
incoming gradient remains on the shared accumulator coordinates.

### dtransforms

\\ \dot L = \dot L_0+\sum_j M_j\left(\frac{\dot P_j}{P_j}\right). \\

### update_dgrad

\\ \dot B_j = \frac{M_j^\top\dot G}{P_j} -\frac{(M_j^\top G)\odot\dot
P_j}{P_j^2}. \\

### jacobian

\\ \begin{aligned} J\_{P_j} &= (I_K\otimes M_j)
\operatorname{Diag}\left(\frac{1}{\operatorname{vec}(P_j)}\right),\\
J\_{L_0} &= I\_{nK}. \end{aligned} \\

Here \\K\\ is the number of classes and \\n\\ is the number of cases.
The probability blocks follow item order and are followed by the
identity for \\L_0\\. `outcomes` exposes the matrix.

Implementation in `src/transformations/multinomial.h`.
