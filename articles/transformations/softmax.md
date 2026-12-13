# 

# Softmax probabilities

A vector of logits \\x\\ describes one probability distribution.

### transform

\\ p_i = \frac{\exp(x_i)}{\sum_j\exp(x_j)}. \\

Adding a common constant to every logit leaves the probabilities
unchanged. The value routine uses this property to subtract the largest
logit before exponentiation.

### update_grad

\\ b = p\odot(g-\mathbf{1}\\p^\top g). \\

Each logit receives the incoming gradient \\g\\ centered around its
probability-weighted mean and multiplied by its probability.

### dtransforms

\\ \dot p = p\odot(\dot x-\mathbf{1}\\p^\top\dot x). \\

The forward and reverse operations use the same weighted centering
because the Jacobian \\J\\ is symmetric.

### update_dgrad

\\ \begin{aligned} \dot J &= \operatorname{Diag}(\dot p)-\dot p
p^\top-p\dot p^\top,\\ \dot b &= J\dot g+\dot Jg. \end{aligned} \\

### jacobian

\\ J = \operatorname{Diag}(p)-pp^\top. \\

The Jacobian is formed explicitly here. The directional and reverse
routines use vector products.

### dconstraints

The probabilities sum to one. In output coordinates the constraint and
its derivatives are

\\ \begin{aligned} c(p)&=\mathbf{1}^\top p-1=0,\\ \nabla
c(p)&=\mathbf{1},\\ \nabla^2 c(p)&=0. \end{aligned} \\

`outcomes` returns `constraints_deriv` and `jacobian`.

Implementation in `src/transformations/softmax.h`.
