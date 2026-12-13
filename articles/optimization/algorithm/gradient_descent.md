# 

# Gradient descent

`src/optimization/algorithm/gradient_descent.h`

Gradient descent moves in the direction in which the loss decreases most
rapidly for a unit move in the model’s metric. It is selected with
`opt = "grad"`. The same routine can serve as the M-step optimizer in
[EM](https://marcosjnez.github.io/latent/articles/optimization/algorithm/EM.md).

### Manifold gradient

The algorithm first retracts the starting point to the model’s manifold.
It evaluates the transformations and loss there, propagates the
estimator gradients back to the free parameters, and converts this
gradient to the manifold gradient \\r\\.

\\ \begin{aligned} F(\theta)&=\sum_j f_j\bigl(z_j(\theta)\bigr), \\
r&=\operatorname{grad} F(\theta). \end{aligned} \\

Here \\z_j(\theta)\\ contains the inputs to estimator \\j\\. In
Euclidean coordinates, \\r\\ is the ordinary gradient.

### Search direction

For a nonzero gradient, the negative gradient gives a descent direction
in the model’s metric.

\\ d=-r,\qquad DF(\theta)\[d\]=-\langle r,r\rangle\_\theta\<0. \\

### update

A
[Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
or
[Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
search chooses the step length \\\alpha\\. The trial point depends on
the retraction \\R\_\theta\\.

\\ \begin{aligned} \theta\_{\mathrm{trial}}&=R\_\theta(\alpha d), \\
R\_\theta(\alpha d)&= \begin{cases} \theta+\alpha d, & \text{Euclidean},
\\\[4pt\] \dfrac{\theta+\alpha d}{\lVert\theta+\alpha d\rVert_2}, &
\text{unit sphere}. \end{cases} \end{aligned} \\

The routine then recomputes the gradient at the selected point. A
smaller loss alone does not determine the size of the next gradient.

### Convergence

Let \\\varepsilon\\ be the tolerance set by `eps`. The routine declares
convergence if the gradient is empty or the Euclidean norm of the
**stored manifold gradient** satisfies

\\ \lVert r\rVert_2\le\varepsilon. \\

After a nonzero step, a strictly positive loss decrease smaller than the
tolerance \\\varepsilon_F\\ set by `df_eps` also declares convergence.

\\ 0\<F\_{\mathrm{old}}-F\_{\mathrm{new}}\<\varepsilon_F. \\

This second rule uses the absolute change in the objective, so the scale
on which the model reports its loss matters.

A line search that returns a zero step ends the run without declaring
convergence. The iteration cap `maxit` and nonfinite loss or gradient
norm also limit the search. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
