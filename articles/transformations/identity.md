# 

# Identity

The identity connects two sets of parameter indices while preserving
their values. Let \\x\\ be an input vector of length \\p\\.

### transform

\\ y = x. \\

Each output copies the corresponding input.

### update_grad

\\ b = g. \\

The loss gradient \\g\\ at the output is added directly to the input
gradient.

### dtransforms

\\ \dot y = \dot x. \\

### update_dgrad

\\ \dot b = \dot g. \\

The derivative of the identity is constant, so only the incoming
gradient can change.

### jacobian

\\ J = I_p. \\

`outcomes` exposes this matrix as `jacobian`.

Implementation in `src/transformations/identity.h`.
