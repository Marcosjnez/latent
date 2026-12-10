# 

# Gradient descent

`src/optimization/algorithm/gradient_descent.h`

Gradient descent moves in the direction in which the loss decreases most
rapidly for a unit move in the model’s metric. It is selected with
`opt = "grad"`. The same routine can serve as the M-step optimizer in
[EM](https://marcosjnez.github.io/latent/articles/optimization/algorithm/EM.md).

### One iteration

Let $`F(\theta)`$ be the sum of the estimator contributions and $`r`$
its manifold gradient at the current parameters $`\theta`$. The
algorithm first retracts the starting point to the model’s manifold. It
evaluates the transformations and loss there, propagates the estimator
gradients back to the free parameters, and converts this gradient to
$`r`$. In Euclidean coordinates, $`r`$ is the ordinary gradient.

The search direction is $`d=-r`$. For a step length $`\alpha`$, the
trial point is

``` math
\theta_{\mathrm{trial}}=R_\theta(\alpha d).
```

Here $`R_\theta`$ is the retraction. For unconstrained parameters the
expression is simply $`\theta+\alpha d`$. For a unit-length vector, the
trial move is normalized to restore unit length. A
[Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
or
[Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
search chooses the step. The routine then recomputes the gradient at the
selected point. A smaller loss alone does not determine the size of the
next gradient.

### When it stops

Let $`\varepsilon`$ be the tolerance set by `eps`. The routine declares
convergence if the gradient is empty or $`\|r\|_2\leq\varepsilon`$. It
uses the Euclidean norm of the **stored manifold gradient** for this
check. After a nonzero step, a strictly positive loss decrease smaller
than `df_eps` also declares convergence. This second rule uses the
absolute change in the objective, so the scale on which the model
reports its loss matters.

A line search that returns a zero step ends the run without declaring
convergence. The iteration cap `maxit` and nonfinite loss or gradient
norm also limit the search. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
