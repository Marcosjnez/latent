# 

# Classification-error probabilities

Each row of \\P\\ contains the posterior class probabilities of a case
or response pattern. With proportional assignment set \\A=P\\. With
modal assignment put a one in the most probable class of each row of
\\A\\ and zeros elsewhere. Let \\w\\ be the case frequencies,
\\W=\operatorname{Diag}(w)\\, \\s=P^\top w\\, and
\\S=\operatorname{Diag}(s)\\. Each class needs positive mass. Let
\\h=1\\ for proportional and \\h=0\\ for modal assignment.

### transform

\\ D = S^{-1}P^\top W A. \\

Row \\k\\ gives the probabilities of assignment to the different classes
conditional on true class \\k\\. For example, \\D\_{12}\\ is the
probability of assigning class 2 to a member of class 1. The helper
`evaluate` keeps the assignments, class masses and weighted posteriors.

### update_grad

\\ \begin{aligned} T &= S^{-1}G,\\ u &= (T\odot D)\mathbf{1},\\ B &= W(A
T^\top+hPT-\mathbf{1}u^\top). \end{aligned} \\

Here \\G\\ is the incoming gradient at \\D\\ and \\B\\ is the
contribution to the gradient at \\P\\. The helper `input_gradient`
computes the expression inside parentheses. The outer multiplication by
\\W\\ applies the case frequencies.

### dtransforms

\\ \begin{aligned} \dot A &= h\dot P,\\ \dot S &=
\operatorname{Diag}(\dot P^\top w),\\ \dot D &= S^{-1}(\dot P^\top
WA+P^\top W\dot A-\dot S D). \end{aligned} \\

The helper `directional` uses the quantities stored by `evaluate`. Modal
derivatives hold the winning class fixed. At a tie, changing the winning
class can cause a discontinuity.

### update_dgrad

\\ \begin{aligned} \dot T &= S^{-1}(\dot G-\dot S T),\\ \dot u &= (\dot
T\odot D+T\odot\dot D)\mathbf{1},\\ \dot B &= W\bigl(\dot A T^\top+A\dot
T^\top\\ &\qquad + h\dot P T+hP\dot T-\mathbf{1}\dot u^\top\bigr).
\end{aligned} \\

### jacobian

\\ \frac{\partial D\_{kc}}{\partial P\_{ij}} = \frac{w_i}{s_k}
\left\[\mathbf{1}\_{j=k}(A\_{ic}-D\_{kc})+
h\\\mathbf{1}\_{j=c}P\_{ik}\right\]. \\

These entries give the effect of posterior class \\j\\ for case \\i\\ on
the probability of assignment to class \\c\\ given true class \\k\\.

### frequency_derivatives

\\ \frac{\partial D\_{kc}}{\partial w_i} =
\frac{P\_{ik}(A\_{ic}-D\_{kc})}{s_k}. \\

This derivative holds the posteriors fixed. It captures a different
source of variation when response-pattern counts are sampled. `outcomes`
exposes \\D\\ as `classification_error`.

Implementation in `src/transformations/classification_error.h`.
