# 

# Crawford–Ferguson rotation

A loading can compete with other factors for the same item, or with
other items for the same factor. The coefficient \\k\\ controls the
relative weight given to these two kinds of complexity.

### param

Let \\\Lambda\\ have \\p\\ rows (items) and \\q\\ columns (factors).
Write \\\odot\\ for entrywise multiplication. The code computes the
competing squared loadings using row and column sums.

\\ \begin{aligned} S&=\Lambda\odot\Lambda,\\
N_m&=\mathbf{1}\_m\mathbf{1}\_m^\top-I_m,\\ K(S)&=(1-k)S N_q+k N_p S.
\end{aligned} \\

For example, \\(SN_q)\_{ij}\\ sums the other squared loadings in row
\\i\\. Neither \\N_q\\ nor \\N_p\\ needs to be formed.

### F

With the Frobenius inner product \\\langle
A,B\rangle=\operatorname{tr}(A^\top B)\\, the criterion is

\\ f=\frac{1}{4}\langle S,K(S)\rangle. \\

The factor of four in the loss accounts for the symmetric pair counts
and the derivative of a squared loading.

### G

\\ G=\Lambda\odot K(S). \\

### dG

For a loading direction \\U\\, differentiate both factors.

\\ \begin{aligned} \dot S&=2\Lambda\odot U,\\ \dot G&=U\odot
K(S)+\Lambda\odot K(\dot S). \end{aligned} \\

### outcomes

The two reported scalars are the loss and a zero placeholder.

\\ (f,\\0). \\

The gradient and its directional derivative accumulate in column-major
order.

Source file `src/estimators/rotation/cf.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
