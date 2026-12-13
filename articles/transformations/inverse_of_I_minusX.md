# 

# Inverse of identity minus a matrix

In a path model this inverse propagates changes through the structural
paths. The implementation checks that the input and the inverse are
finite.

### transform

\\ Z = (I-X)^{-1}. \\

### update_grad

\\ B = Z^\top GZ^\top. \\

Here \\G\\ is the incoming matrix gradient at \\Z\\ and \\B\\ is the
contribution to the gradient at \\X\\.

### dtransforms

\\ \dot Z = Z\dot X Z. \\

Differentiating \\(I-X)Z=I\\ gives \\(I-X)\dot Z=\dot X Z\\. Multiplying
on the left by \\Z\\ gives the displayed direction.

### update_dgrad

\\ \dot B = \bigl(\dot Z^\top GZ^\top+Z^\top\dot G Z^\top+Z^\top G\dot
Z^\top\bigr). \\

Here \\\dot G\\ is the directional change in the gradient arriving from
subsequent operations.

### jacobian

\\ J = (Z^\top\otimes Z). \\

The Jacobian uses column-major coordinates. `outcomes` exposes this
matrix as `jacobian`.

Implementation in `src/transformations/inverse_of_I_minusX.h`.
