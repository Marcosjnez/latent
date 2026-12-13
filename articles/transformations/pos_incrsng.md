# 

# Positive increasing values

To obtain ordered positive values, the transformation first builds
positive increments and then adds them cumulatively. Let \\C\\ be the
lower triangular matrix of ones.

### transform

\\ u = \exp(x),\qquad y = Cu. \\

For example, \\y_2=e^{x_1}+e^{x_2}\\. The implementation uses a
truncated exponential for numerical range.

### update_grad

\\ b = u\odot(C^\top g). \\

The reverse cumulative sum of the incoming gradient \\g\\ collects all
outputs reached by each increment.

### dtransforms

\\ \dot u = u\odot\dot x,\qquad \dot y = C\dot u. \\

A change to one increment reaches that position and all later outputs.

### update_dgrad

\\ \dot b = \dot u\odot(C^\top g)+u\odot(C^\top\dot g). \\

### jacobian

\\ J = C\operatorname{Diag}(u). \\

`outcomes` exposes this lower triangular Jacobian.

Implementation in `src/transformations/pos_incrsng.h`.
