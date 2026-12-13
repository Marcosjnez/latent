# 

# Oblimin rotation

Oblimin measures overlap between squared loadings within an item. Its
parameter \\\gamma\\ also adjusts this overlap using the average across
items.

### param

Let \\\Lambda\\ be the \\p\times q\\ loading matrix and \\\odot\\ denote
entrywise multiplication. The code stores \\S\\ and \\K(S)\\.

\\ \begin{aligned} S&=\Lambda\odot\Lambda,\\
N&=\mathbf{1}\_q\mathbf{1}\_q^\top-I_q,\\
C\_\gamma&=I_p-\frac{\gamma}{p}\mathbf{1}\_p\mathbf{1}\_p^\top,\\
K(S)&=C\_\gamma S N. \end{aligned} \\

Multiplying by \\N\\ sums the other factors. Multiplying by
\\C\_\gamma\\ subtracts a fraction \\\gamma\\ of each column mean.
`other_factors` applies these two operations using row and column sums.

### F

With the Frobenius inner product \\\langle
A,B\rangle=\operatorname{tr}(A^\top B)\\, the criterion is

\\ f=\frac{1}{4}\langle S,K(S)\rangle. \\

When \\\gamma=0\\, only the within-item overlap contributes.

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

Source file `src/estimators/rotation/oblimin.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
