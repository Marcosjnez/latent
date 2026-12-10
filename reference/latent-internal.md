# Model construction, estimation, and reporting helpers

The fitting functions construct a model from free coordinates, a
sequence of parameter transformations, and one or more contributions to
a scalar objective. These routines implement the individual steps. The
model help pages describe the arguments accepted by the user-facing
functions.

## Details

For a transformation \\z=t(x)\\, its Jacobian \\J\\ maps a parameter
direction \\u\\ to \\Ju\\. The reverse operation sends an incoming
gradient \\b\\ to \\J^\top b\\. The optimizer adds the criterion
contributions, propagates their derivatives to free coordinates, and
uses the specified manifold to obtain a feasible search direction. The
low-level routines require the parameter indices and control structures
assembled by the fitting functions.

## See also

[`lca`](https://marcosjnez.github.io/latent/reference/lca.md),
[`lcfa`](https://marcosjnez.github.io/latent/reference/lcfa.md),
[`lefa`](https://marcosjnez.github.io/latent/reference/lefa.md),
[`hessian`](https://marcosjnez.github.io/latent/reference/hessian.md),
[`jacobian`](https://marcosjnez.github.io/latent/reference/jacobian.md)
