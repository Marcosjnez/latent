# 

# Limited-memory BFGS

`src/optimization/algorithm/lbfgs.h`

L-BFGS learns how the gradient changes when the parameters move. It
stores a short history of these changes and uses them to scale the next
search direction. This is the default optimizer for
[`lcfa()`](https://marcosjnez.github.io/latent/articles/optimization/reference/lcfa.md)
and
[`lca()`](https://marcosjnez.github.io/latent/articles/optimization/reference/lca.md).
It can also be requested for an
[EM](https://marcosjnez.github.io/latent/articles/optimization/algorithm/EM.md)
M step with `mopt = "lbfgs"`.

### update

Let \\\theta\\ be the vector of free coordinates and \\r\\ the manifold
gradient. The first direction is \\d=-r\\. An
[Armijo](https://marcosjnez.github.io/latent/articles/optimization/step_size/armijo.md)
or
[Wolfe](https://marcosjnez.github.io/latent/articles/optimization/step_size/wolfe.md)
search selects the step length \\\alpha\\. After an accepted step, form
the parameter and gradient differences.

\\ \begin{aligned}
\theta\_{\mathrm{new}}&=R\_{\theta\_{\mathrm{old}}}(\alpha d), \\
s&=\theta\_{\mathrm{new}}-\theta\_{\mathrm{old}}, \\
y&=r\_{\mathrm{new}}-r\_{\mathrm{old}}. \end{aligned} \\

Both differences use the stored coordinates, including when a retraction
was used. A positive value of \\s^\top y\\ indicates that moving along
\\s\\ increased the gradient along that direction. In one dimension, for
\\F(\theta)=a\theta^2/2\\ with \\a\>0\\, we have \\y=as\\, so a single
nonzero pair recovers the inverse curvature \\s/y=1/a\\.

### Curvature check

A pair is usable only if the relevant quantities are finite and

\\ \begin{aligned} y^\top y &\>0, \\ s^\top y
&\>\sqrt{\epsilon\_{\mathrm{mach}}}\\\lVert s\rVert_2\lVert y\rVert_2.
\end{aligned} \\

The algorithm keeps recent pairs in a buffer whose capacity is the
smaller of `M` and `maxit`. When the newest pair fails the check, it
uses \\-r\_{\mathrm{new}}\\ for the next step and retains the older
pairs for later use.

### First loop

Start with \\v=r\_{\mathrm{new}}\\. Visit the pairs from newest to
oldest, saving \\a_i\\ for the second loop.

\\ \begin{aligned} \rho_i&=\frac{1}{s_i^\top y_i}, \\ a_i&=\rho_i
s_i^\top v, \\ v&\leftarrow v-a_i y_i. \end{aligned} \\

### Scaling

Use the newest pair \\(s,y)\\ to set the initial scale of the
inverse-curvature approximation.

\\ v\leftarrow\frac{s^\top y}{y^\top y}\\v. \\

### Second loop

Visit the pairs from oldest to newest.

\\ \begin{aligned} b_i&=\rho_i y_i^\top v, \\ v&\leftarrow
v+(a_i-b_i)s_i. \end{aligned} \\

With \\p\\ free coordinates and \\m\\ retained pairs, both the storage
and the work of the recursion scale as \\O(mp)\\.

### Search direction

The routine uses the candidate direction \\-v\\ only when it is finite
and gives a negative slope. Otherwise it clears the history.

\\ d\_{\mathrm{new}}= \begin{cases} -v,& v\text{ finite and }v^\top
r\_{\mathrm{new}}\>0, \\ -r\_{\mathrm{new}},& \text{otherwise}.
\end{cases} \\

### Convergence

At each loop entry the method declares convergence when \\r\\ is empty
or the root-mean-square gradient component falls within the tolerance
\\\varepsilon\\ set by `eps`.

\\ \frac{\lVert r\rVert_2}{\sqrt p}\le\varepsilon. \\

A zero step ends the run. The maximum number of updates is `maxit`.
Setting `M = 0` uses steepest-descent directions throughout, with the
L-BFGS stopping rule. [Optimization
overview](https://marcosjnez.github.io/latent/articles/optimization/optimization.md).
