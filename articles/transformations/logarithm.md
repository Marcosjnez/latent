# 

# Logarithm

The logarithm changes a positive coordinate \\x_i\\ into a real-valued
coordinate. All operations on vectors below act entry by entry.

### transform

\\ y = \log x. \\

With \\x=(1,e,e^2)^\top\\, for example, the output is \\(0,1,2)^\top\\.
The value routine uses Armadillo’s truncated logarithm. Its derivative
routines divide by the original input, so the smooth formulas apply for
\\x_i\>0\\.

### update_grad

\\ b = \frac{g}{x}. \\

Here \\g\\ is the gradient of the loss with respect to the log
coordinates. The contribution \\b\\ is added in the original
coordinates.

### dtransforms

\\ \dot y = \frac{\dot x}{x}. \\

A dot denotes a perturbation at the current value of \\x\\.

### update_dgrad

\\ \dot b = \frac{\dot g}{x}-\frac{g\odot\dot x}{x^2}. \\

As \\x\\ moves, both \\g\\ and the reciprocal \\1/x\\ can change. For a
scalar \\x=2\\ with \\g=3\\, moving in direction \\\dot x=1\\ while
\\g\\ stays fixed changes the input gradient at rate \\-3/4\\.

### jacobian

\\ J = \operatorname{Diag}\left(\frac{1}{x}\right). \\

Each output depends only on the matching input. `outcomes` exposes the
Jacobian.

Implementation in `src/transformations/logarithm.h`.
