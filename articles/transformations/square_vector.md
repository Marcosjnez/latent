# 

# Squaring a vector

Squaring a vector entry by entry gives nonnegative output. Here
\\\odot\\ denotes entrywise multiplication.

### transform

\\ y = x\odot x. \\

The inputs \\x_i\\ and \\-x_i\\ give the same output.

### update_grad

\\ b = 2x\odot g. \\

For a given incoming gradient \\g\\, opposite inputs give opposite
gradient contributions.

### dtransforms

\\ \dot y = 2x\odot\dot x. \\

### update_dgrad

\\ \dot b = 2x\odot\dot g+2\dot x\odot g. \\

Here \\\dot g\\ is the directional change of the incoming gradient. At
\\x_i=0\\ the first derivative vanishes, but the curvature term \\2\dot
x_i g_i\\ can still contribute.

### jacobian

\\ J = 2\operatorname{Diag}(x). \\

`outcomes` exposes the Jacobian.

Implementation in `src/transformations/square_vector.h`.
