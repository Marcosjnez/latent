# 

# The Newton trust-region step

A trust region limits how far the optimizer relies on a local quadratic
approximation. Its radius determines the proposal, and the agreement
between predicted and actual improvement determines the next radius.
This is the default step for
[Newton–CG](https://marcosjnez.github.io/latent/articles/optimization/algorithm/newton.md)
when no step method is supplied. Select it explicitly with
`step = "trust"`. It is also available for a Newton M step inside EM.

### Bounded Newton proposal

At the current point \\\theta\\, let \\r\\ be the manifold gradient and
\\H\[d\]\\ the manifold Hessian applied to direction \\d\\. [Truncated
conjugate
gradients](https://marcosjnez.github.io/latent/articles/optimization/direction/tcg.md)
approximately minimize the quadratic model under the radius constraint.

\\ \begin{aligned} m(d)&=F(\theta)+r^\top d+\tfrac12 d^\top H\[d\], \\
\lVert d\rVert_2&\le\Delta. \end{aligned} \\

The norm and the dot products are evaluated in the stored parameter
coordinates. The radius \\\Delta\\ starts at one and is retained between
proposals within this Newton run. The inner solver reports whether the
proposal reached the boundary.

### Predicted reduction

The outer step evaluates one Hessian action along the returned \\d\\.

\\ \begin{aligned} p&=m(0)-m(d) \\ &=-r^\top d-\tfrac12 d^\top H\[d\].
\end{aligned} \\

A nonfinite direction or a nonfinite or nonpositive \\p\\ leaves the
current point in place and shrinks the radius to \\\Delta/4\\.

### Actual reduction

Otherwise the algorithm evaluates one feasible candidate \\\theta\_+\\
and compares the loss reduction with its prediction.

\\ \begin{aligned} \theta\_+&=R\_\theta(d), \\
a&=F(\theta)-F(\theta\_+), \\ \rho&=\frac{a}{p}. \end{aligned} \\

The ratio is one when the model predicts the improvement exactly.
Nonfinite coordinates, transformed quantities, candidate loss or ratio
count as a failed proposal. The code sets \\\rho=-\infty\\ for such a
candidate.

### update

The method accepts the candidate only if the ratio exceeds \\0.20\\.

\\ \theta\_{\mathrm{new}}= \begin{cases} \theta\_+, & \rho\>0.20, \\
\theta, & \rho\le 0.20. \end{cases} \\

After a rejected candidate, the routine rebuilds the model quantities at
the retained point and records zero loss change.

### Radius update

The next radius depends on the same ratio and on whether the proposal
reached the boundary. Write \\b=1\\ for a boundary step and \\b=0\\
otherwise.

\\ \Delta\_{\mathrm{new}}= \begin{cases} \Delta/4,& \rho\<0.25, \\
\min(2\Delta,10),& \rho\>0.75,\\ b=1, \\ \Delta,& \text{otherwise}.
\end{cases} \\

When \\0.20\<\rho\<0.25\\, the optimizer accepts the parameters and
reduces the distance trusted for the next iteration. Each call makes one
proposal. A smaller radius takes effect on the next Newton iteration.

### When the quadratic model is exact

For \\F(\theta)=(\theta-3)^2/2\\, take \\\theta=0\\ and \\\Delta=1\\.
The gradient is \\-3\\ and the Hessian is one. The unrestricted Newton
step would be three, so the bounded proposal is \\d=1\\. Both predicted
and actual reductions equal \\2.5\\. Thus \\\rho=1\\, the candidate is
accepted, and the boundary hit doubles the radius to two. The next
proposal can reach \\\theta=3\\.

[Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md)

Source files `src/optimization/step_update/trust.h` and
`src/optimization/stepsize.h`.
