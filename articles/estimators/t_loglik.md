# 

# Student t likelihood with location, scale and degrees of freedom

This unregistered prototype describes a Student $`t`$ density for each
observation $`y`$. Its inputs are a location $`\mu`$, a scale $`s>0`$
and degrees of freedom $`\nu>0`$. Small $`\nu`$ permits heavier tails.
The class and factory in this header are named `t3_loglik` and
`choose_t3_loglik`.

### Density and scores

`param` reads the location, scale and degrees-of-freedom blocks in that
order. Write $`z=(y-\mu)/s`$ for the standardized residual,
$`q=\nu+z^2`$ and $`a=(\nu+1)/q`$. `log_t3` computes

``` math
\ell=
\log\Gamma\!\left(\frac{\nu+1}{2}\right)-\log\Gamma\!\left(\frac{\nu}{2}\right)
-\log s-\frac12\log(\nu\pi)-\frac{\nu+1}{2}\log(q/\nu).
```

With $`w=az^2`$ and $`\psi`$ the digamma function, the three log-density
score helpers `dlog_t3_mu`, `dlog_t3_sigma` and `dlog_t3_nu` evaluate

``` math
s_\mu=\frac{az}{s},\qquad s_s=\frac{w-1}{s},\qquad
s_\nu=\frac12\left[
\psi\!\left(\frac{\nu+1}{2}\right)-\psi\!\left(\frac{\nu}{2}\right)
-\log(q/\nu)+\frac{w-1}{\nu}
\right].
```

`F` adds $`-\sum\ell`$ across cells, `G` uses the negative of these
scores and `outcomes` stores $`\sum\ell`$. The factor $`a`$ downweights
a large standardized residual in the location score.

### Directional curvature

A directional derivative can be written without a dense three-by-three
matrix. For a direction $`(\dot\mu,\dot s,\dot\nu)`$, first compute

``` math
\dot z=-\frac{\dot\mu+z\dot s}{s},\quad
\dot q=\dot\nu+2z\dot z,\quad
\dot a=\frac{\dot\nu-a\dot q}{q},\quad
\dot w=z^2\dot a+2az\dot z .
```

Then the changes in the three scores are

``` math
\begin{aligned}
\dot s_\mu&=(z\dot a+a\dot z-s_\mu\dot s)/s,\\
\dot s_s&=(\dot w-s_s\dot s)/s,\\
\dot s_\nu&=\tfrac12\left[
\tfrac12\left\{\psi_1\!\left(\tfrac{\nu+1}{2}\right)-\psi_1\!\left(\tfrac{\nu}{2}\right)\right\}\dot\nu
-\dot q/q+\dot\nu/\nu+\dot w/\nu-(w-1)\dot\nu/\nu^2
\right],
\end{aligned}
```

where $`\psi_1`$ is the trigamma function. Negating these three
quantities gives the mathematical directional gradient of the loss. The
prototype omits `dG` and exports no score or information matrix. `param`
fills each block in column order and `G` packs its derivatives in row
order, which can permute derivatives of matrix-shaped inputs.

Source file `src/estimators/loglik/t_loglik.h`.
