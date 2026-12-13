# 

# Cross-product of a matrix

For a square \\p\times p\\ input \\X\\, each entry of the Gram matrix
\\R\\ is an inner product of columns of \\X\\.

### transform

\\ R = X^\top X. \\

### update_grad

\\ B = X(G+G^\top). \\

Let \\G\\ be the gradient arriving at \\R\\. The two terms in the input
gradient contribution \\B\\ arise because \\X\\ enters both factors.
When output entries share storage, the reverse routines keep the
gradient on the last entry assigned to each shared index, setting
earlier copies to zero.

### dtransforms

\\ \dot R = \dot X^\top X+X^\top\dot X. \\

### update_dgrad

\\ \dot B = \dot X(G+G^\top)+X(\dot G+\dot G^\top). \\

### jacobian

\\ J\_{\cdot k} = \operatorname{vec}(E_k^\top X+X^\top E_k). \\

To obtain column \\k\\, use a matrix \\E_k\\ with a unit in the \\k\\th
column-major input position and zeros elsewhere. `outcomes` exposes the
local Jacobian.

Implementation in `src/transformations/crossprod.h`.
