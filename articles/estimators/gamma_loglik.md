# 

# Gamma likelihood in shape and rate

This unregistered prototype describes a gamma distribution for a
positive observation $`y`$. Its two positive parameters are shape $`a`$
and **rate** $`b`$, giving a mean of $`a/b`$.

### Loss and physical-coordinate derivatives

`choose_gamma_loglik` allocates a shape matrix and a rate matrix
matching the data. `param` reads the selected transformed coordinates in
two consecutive blocks, first shapes and then rates. For each cell,
`log_gamma_dist` computes

``` math
\ell(a,b)=a\log b-\log\Gamma(a)+(a-1)\log y-by .
```

`F` adds $`-\sum\ell`$ across cells and `outcomes` stores $`\sum\ell`$.
With $`\psi`$ the digamma function, the two log-density helpers
`dlog_gamma_alpha` and `dlog_gamma_beta` give

``` math
s_a=\log b-\psi(a)+\log y,\qquad s_b=a/b-y .
```

The negative log-likelihood gradient in these coordinates is
$`-(s_a,s_b)^\mathsf T`$. Its change in a direction $`(\dot a,\dot b)`$
follows by multiplying by the observed Hessian, with $`\psi_1`$ denoting
the trigamma function,

``` math
H=\begin{pmatrix}
\psi_1(a)&-1/b\\
-1/b&a/b^2
\end{pmatrix},\qquad
\dot g=H\begin{pmatrix}\dot a\\\dot b\end{pmatrix}.
```

### What the prototype implements

`G` forms $`(-a\,s_a,-b\,s_b)`$, the loss derivatives with respect to
*log* shape and *log* rate. `param` reads shape and rate directly, so
the two methods assume different input coordinates. It also creates
local shape and rate matrices that hide the members subsequently read by
`G`. Within each parameter block, `param` fills by columns and `G` packs
by rows. The header omits `dG` and exports no information or
observation-level score matrix. The Hessian above describes the stated
density in physical coordinates.

Source file `src/estimators/loglik/gamma_loglik.h`.
