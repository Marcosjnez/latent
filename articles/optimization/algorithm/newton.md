# 

# Newton with conjugate gradients

`src/optimization/algorithm/newton.h`

Newton’s method uses curvature to decide how far and in which direction
to move. With `opt = "newton"`, the package obtains curvature by
applying the manifold Hessian to directions. This lets it fit a model
without assembling and factoring a dense Hessian on each iteration.

### Local quadratic model

Let \\r\\ be the manifold gradient at the feasible point \\\theta\\, and
write \\H\[d\]\\ for the manifold Hessian applied to a tangent direction
\\d\\. In the stored coordinates the optimizer uses the approximation

\\ \begin{aligned} F\bigl(R\_\theta(d)\bigr)&\approx m(d), \\
m(d)&=F(\theta)+r^\top d+\tfrac12 d^\top H\[d\]. \end{aligned} \\

Here \\R\_\theta(d)\\ retracts the move to the manifold.

### tcg

For an unconstrained positive-definite quadratic, the minimizing
direction solves the Newton equation

\\ H\[d\]=-r. \\

For example, on a Euclidean quadratic with a diagonal Hessian, an exact
Newton direction divides each negative gradient component by the
curvature of that coordinate. Coordinates with greater curvature receive
smaller displacements for the same gradient.

The code approximately solves the local problem using [truncated
conjugate
gradients](https://marcosjnez.github.io/latent/articles/optimization/direction/tcg.md).
Each Hessian action differentiates the transformations and estimator
gradient, propagates the result back to the free coordinates, and
applies the manifold’s curvature correction. The inner iteration limit
is `tcg_maxit`.

### Trust region

The default [trust-region
step](https://marcosjnez.github.io/latent/articles/optimization/step_size/trust.md)
asks the inner solver to keep the displacement within a radius
\\\Delta\\.

\\ \min\_{\lVert d\rVert_2\le\Delta}m(d). \\

The step compares the actual loss decrease with the quadratic prediction
before accepting the displacement. A rejected proposal retains
\\\theta\\. The next outer iteration can try a smaller radius.

### Line search

With
[Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
or
[Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md),
the inner solver proposes a direction \\d\_{\mathrm{CG}}\\ without a
radius bound. Use it when both the direction and the slope \\s=r^\top
d\_{\mathrm{CG}}\\ are finite and the slope is negative.

\\ d= \begin{cases} d\_{\mathrm{CG}}, & d\_{\mathrm{CG}},s\text{ finite
and }s\<0, \\ -r, & \text{otherwise}. \end{cases} \\

### update

The trust-region method uses the proposal as it stands or rejects it. A
line search selects a length \\\alpha\\.

\\ \theta\_{\mathrm{new}}= \begin{cases} R\_\theta(d),&\text{trust
region, accepted}, \\ \theta,&\text{trust region, rejected}, \\
R\_\theta(\alpha d),&\text{line search}. \end{cases} \\

After either update the outer loop evaluates the gradient at the
selected point.

### Convergence

Let \\p\\ be the number of stored free coordinates and \\\varepsilon\\
the tolerance set by `eps`. The method checks convergence at loop entry
and after an update using

\\ \frac{\lVert r\rVert_2}{\sqrt p}\<\varepsilon. \\

An empty gradient also qualifies at loop entry. An outer iteration
counts one proposal, including a rejected trust-region proposal.
Reaching `maxit` alone does not establish convergence. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
