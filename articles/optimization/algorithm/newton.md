# 

# Newton with conjugate gradients

`src/optimization/algorithm/newton.h`

Newton’s method uses curvature to decide how far and in which direction
to move. With `opt = "newton"`, the package obtains curvature by
applying the manifold Hessian to directions. This lets it fit a model
without assembling and factoring a dense Hessian on each iteration.

### The local quadratic model

Let $`r`$ be the manifold gradient at the feasible point $`\theta`$, and
write $`H[d]`$ for the manifold Hessian applied to a tangent direction
$`d`$. In the stored coordinates the optimizer uses the approximation

``` math
F(R_\theta(d))\ \approx\
F(\theta)+r^\top d+\tfrac12 d^\top H[d],
```

where $`R_\theta(d)`$ retracts the move to the manifold. For an
unconstrained positive-definite quadratic, the minimizing direction
solves $`H[d]=-r`$. The code approximately solves the local problem
using [truncated conjugate
gradients](https://marcosjnez.github.io/latent/articles/optimization/direction/tcg.md).
Each Hessian action differentiates the transformations and estimator
gradient, propagates the result back to the free coordinates, and
applies the manifold’s curvature correction. The inner iteration limit
is `tcg_maxit`.

### Choosing the update

- **Trust region.** The default [trust-region
  step](https://marcosjnez.github.io/latent/articles/optimization/step_size/trust.md)
  asks the inner solver to keep $`\|d\|_2`$ within a radius. It compares
  the actual loss decrease with the quadratic prediction before
  accepting the displacement. A rejected proposal retains $`\theta`$.
  The next outer iteration can try a smaller radius.
- **Line search.** With
  [Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
  or
  [Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md),
  the inner solver first proposes a direction without a radius bound. If
  the direction or slope is nonfinite, or $`r^\top d\geq 0`$, the outer
  algorithm switches to $`d=-r`$. The search then chooses $`\alpha`$ in
  $`R_\theta(\alpha d)`$.

After either update, the outer loop evaluates the gradient at the
selected point. For example, on a Euclidean quadratic with a diagonal
Hessian, an exact Newton direction divides each gradient component by
the curvature of that coordinate. Coordinates with greater curvature
receive smaller displacements for the same gradient.

### Convergence

Let $`p`$ be the number of stored free coordinates and $`\varepsilon`$
the tolerance set by `eps`. Convergence is checked at loop entry and
after an update using $`\|r\|_2/\sqrt p<\varepsilon`$. An empty gradient
also qualifies at loop entry. An outer iteration counts one proposal,
including a rejected trust-region proposal. Reaching `maxit` alone does
not establish convergence. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
