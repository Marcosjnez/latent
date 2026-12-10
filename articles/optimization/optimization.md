# 

# How latent chooses an optimization step

An optimizer starts from a feasible parameter vector and tries to
decrease the model’s loss. Three decisions determine its next move. The
**algorithm** chooses which derivatives to use, a **direction** says how
the coordinates should change together, and a **step rule** decides how
far to go or whether to keep the proposal. The [fitting
pipeline](https://marcosjnez.github.io/latent/articles/pipeline.md)
explains how the model supplies the loss and its derivatives.

### Algorithms

| Algorithm | How it proposes a move | Step selection |
|----|----|----|
| [Gradient descent](https://marcosjnez.github.io/latent/articles/optimization/algorithm/gradient_descent.md) | Follow the negative manifold gradient. | Wolfe by default, or Armijo. |
| [L-BFGS](https://marcosjnez.github.io/latent/articles/optimization/algorithm/lbfgs.md) | Use recent parameter and gradient differences to approximate inverse curvature. | Wolfe by default, or Armijo. |
| [Newton–CG](https://marcosjnez.github.io/latent/articles/optimization/algorithm/newton.md) | Use Hessian–vector products to fit a local quadratic model. | Trust region by default, or either line search. |
| [Expectation–maximization](https://marcosjnez.github.io/latent/articles/optimization/algorithm/EM.md) | Compute posterior weights, hold them fixed for a numerical M step, then reevaluate the observed-data objective. | The M-step optimizer selects the step rule. |

Use the respective strings `"grad"`, `"lbfgs"`, `"newton"` or `"em"` for
`control$opt` where supported. For example,
[`lca()`](https://marcosjnez.github.io/latent/articles/reference/lca.md)
and
[`lcfa()`](https://marcosjnez.github.io/latent/articles/reference/lcfa.md)
default to L-BFGS, while
[`lrotate()`](https://marcosjnez.github.io/latent/articles/reference/lrotate.md)
defaults to Newton–CG. In
[`lefa()`](https://marcosjnez.github.io/latent/articles/reference/lefa.md),
`control.efa` and `control.rotation` configure the extraction and the
rotation separately. For an EM fit with
[`lca()`](https://marcosjnez.github.io/latent/articles/reference/lca.md),
`control$mopt` selects the inner optimizer.

### Directions

Write $`F`$ for the current loss and $`r`$ for its manifold gradient.
Gradient descent proposes $`d=-r`$. L-BFGS proposes $`d=-Br`$, where
$`B`$ is its inverse-curvature approximation. Newton–CG instead builds a
direction by approximately minimizing

``` math
m(d)=F+r^\top d+\tfrac12 d^\top H[d].
```

Here $`H[d]`$ is the manifold Hessian applied to one direction. The
optimizer evaluates the dot products in the stored parameter
coordinates. The [truncated conjugate-gradient
solver](https://marcosjnez.github.io/latent/articles/optimization/direction/tcg.md)
constructs the Newton move using these products. In trust-region mode it
limits the move to a ball of radius $`\Delta`$. In line-search mode it
returns a direction whose length the line search can adjust. Gradient
descent and L-BFGS construct their directions inside their own algorithm
routines.

### Step size

A line search tests a step length $`\alpha`$ along the proposed
direction $`d`$. On an unconstrained block the trial point is
$`\theta+\alpha d`$. On a constrained block the manifold’s retraction
turns the trial move into a feasible point.

- [Armijo
  backtracking](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
  asks whether the loss fell sufficiently relative to the predicted
  first-order decrease. If the trial fails, it shortens the step.
- [Wolfe line
  search](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
  also examines the slope at the trial point. A step that is too short
  can be increased. Its page explains which point is returned if the
  search uses all its trials.
- [Trust-region
  update](https://marcosjnez.github.io/latent/articles/optimization/step_size/trust.md)
  compares the actual loss decrease with the quadratic model’s
  prediction. It accepts or rejects the proposed move and adjusts the
  radius for the next Newton iteration.

In the fitting controls, `step = "trust"` pairs with `opt = "newton"` or
with `mopt = "newton"` inside EM. `tcg_maxit` limits the inner Newton
solve, `step_maxit` limits line-search trials, and `maxit` limits outer
iterations. EM has a separate `mstep_maxit` for each numerical M step.
Thus one reported iteration can involve several loss or Hessian–vector
evaluations.

### Compare two fits with a known answer

Suppose three untreated subjects have visit counts 1, 2 and 3, and three
treated subjects have counts 5, 6 and 7. A Poisson regression with a
treatment indicator must reproduce the group means, 2 and 6. With a log
link that gives an intercept of $`\log 2`$ and a treatment coefficient
of $`\log(6/2)=\log 3`$. This lets us check two optimizers against a
known solution.

``` r

library(latent)

visits <- c(1, 2, 3, 5, 6, 7)
groups <- data.frame(treated = c(0, 0, 0, 1, 1, 1))

fit_lbfgs <- pois_reg(visits, X = groups,
                      control = list(opt = "lbfgs", step = "wolfe"))
fit_newton <- pois_reg(visits, X = groups,
                       control = list(opt = "newton", step = "trust"))

cbind(LBFGS = exp(fit_lbfgs@parameters$beta[, 1]),
      Newton = exp(fit_newton@parameters$beta[, 1]))
```

The first row gives the fitted mean count in the untreated group. The
second gives the treated-to-untreated rate ratio. In both fits these are
approximately 2 and 3, respectively.

### Read the result

`fit@Optim$f` is the final objective and `fit@Optim$convergence` records
whether the selected run met its algorithm’s stopping rule.
`fit@Optim$iterations` counts outer iterations. For gradient descent,
L-BFGS and Newton–CG, `ng` is the Euclidean norm of the stored
manifold-gradient vector. For EM it stores the final relative change in
the observed objective. The vector `rg` contains the final manifold
gradient, including for EM.

When several starts are used, each has its own model state. The usual
fitting path returns the start with the smallest finite objective.
Selection uses the objective value, so the convergence flag still
matters when interpreting that solution.

The common driver is in `src/optimizer.h`. Algorithm and step selection
are implemented in `src/optimization/optim.h` and
`src/optimization/stepsize.h`.
