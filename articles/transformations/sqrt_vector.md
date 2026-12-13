# 

# Square root of a vector

The square root converts variances to standard deviations, for example.
Division, powers and square roots here act entry by entry.

### transform

\\ y = \sqrt{x}. \\

The value exists at zero, while a finite ordinary derivative requires
\\x_i\>0\\.

### update_grad

\\ b = \frac{g}{2y}. \\

The incoming gradient \\g\\ at \\y\\ is scaled by the reciprocal of
twice the square root.

### dtransforms

\\ \dot y = \frac{\dot x}{2y}. \\

### update_dgrad

\\ \dot b = \frac{\dot g}{2y}-\frac{g\odot\dot x}{4y^3}. \\

Here \\\dot g\\ is the directional change in the incoming gradient.
Small positive inputs amplify both the first derivative and the
curvature term.

### jacobian

\\ J = \operatorname{Diag}\left(\frac{1}{2y}\right). \\

`outcomes` exposes the Jacobian.

Implementation in `src/transformations/sqrt_vector.h`.
