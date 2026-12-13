# 

# Exponential

The exponential represents a positive parameter on an unconstrained log
scale. Here \\\odot\\ denotes entrywise multiplication.

### transform

\\ y = \exp(x). \\

At \\x_i=0\\, the transformed parameter and its local slope both equal
one. The implementation uses Armadillo’s truncated exponential and
reuses the computed value as its slope. The smooth formulas apply within
the exponential’s numerical range.

### update_grad

\\ b = y\odot g. \\

Each input receives the incoming gradient \\g\\ at \\y\\ multiplied by
its local slope.

### dtransforms

\\ \dot y = y\odot\dot x. \\

### update_dgrad

\\ \begin{aligned} \dot b &= y\odot\dot g+\dot y\odot g\\ &= y\odot(\dot
g+\dot x\odot g). \end{aligned} \\

The second term reflects the curvature of the exponential.

### jacobian

\\ J = \operatorname{Diag}(y). \\

`outcomes` exposes the Jacobian.

Implementation in `src/transformations/exponential.h`.
