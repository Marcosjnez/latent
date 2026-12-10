# 

# Beta likelihood in mean and precision

For a response $`0<y<1`$, this unregistered prototype describes a beta
density with mean $`0<m<1`$ and precision $`\phi>0`$. The usual shape
parameters are $`a=m\phi`$ and $`b=(1-m)\phi`$. Increasing $`\phi`$
concentrates the density around $`m`$.

### Mean, precision and loss

`param` reads the means first and the precisions second, one value per
data cell. `log_beta_mean` evaluates

``` math
\ell(m,\phi)=\log\Gamma(\phi)-\log\Gamma(a)-\log\Gamma(b)
              +(a-1)\log y+(b-1)\log(1-y).
```

`F` adds $`-\sum\ell`$ and `outcomes` stores $`\sum\ell`$. Let $`\psi`$
denote the digamma function and write the two shape scores as a column
vector $`s`$,

``` math
s=
\begin{pmatrix}
\psi(\phi)-\psi(a)+\log y\\
\psi(\phi)-\psi(b)+\log(1-y)
\end{pmatrix},
\qquad
J=\frac{\partial(a,b)}{\partial(m,\phi)}
=\begin{pmatrix}\phi&m\\-\phi&1-m\end{pmatrix}.
```

`dlog_beta_mu` and `dlog_beta_phi` are the two components of
$`J^\mathsf T s`$. Explicitly they are $`\phi(s_1-s_2)`$ and
$`m s_1+(1-m)s_2`$. The loss gradient in mean and precision coordinates
is $`g=-J^\mathsf Ts`$.

### Directional curvature

For $`h=(\dot m,\dot\phi)^\mathsf T`$, the physical-coordinate loss
gradient has directional derivative

``` math
\dot g=-\dot J^\mathsf T s+J^\mathsf T H_{ab}Jh,\qquad
\dot J=\begin{pmatrix}\dot\phi&\dot m\\-\dot\phi&-\dot m\end{pmatrix},
```

where
$`H_{ab}=\operatorname{diag}(\psi_1(a),\psi_1(b))-\psi_1(\phi)\mathbf1\mathbf1^\mathsf T`$
is the loss Hessian in shape coordinates and $`\psi_1`$ is the trigamma
function. The first term accounts for the change in the map from means
and precisions to shapes.

### What the prototype implements

`G` multiplies the two components of $`g`$ by $`m(1-m)`$ and $`\phi`$,
respectively. These factors correspond to logit-mean and log-precision
inputs. `param` reads physical means and precisions directly and stores
them in local variables that hide the members subsequently used by `G`.
Within each block, it fills by columns while `G` packs by rows. The
factory `choose_beta_mean_loglik` also names a different class from
`beta_loglik`. The header omits `dG` and exports no score or information
matrix. The curvature above belongs to the mathematical density.

Source file `src/estimators/loglik/beta_loglik.h`.
