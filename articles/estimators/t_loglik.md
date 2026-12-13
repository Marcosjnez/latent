# 

# Student t likelihood with location, scale and degrees of freedom

This unregistered prototype describes a Student \\t\\ density for each
observation \\y\\. Its inputs are a location \\\mu\\, a scale \\s\>0\\
and degrees of freedom \\\nu\>0\\. Small \\\nu\\ permits heavier tails.
The class and factory in this header are named `t3_loglik` and
`choose_t3_loglik`.

### param

Read the location, scale and degrees-of-freedom blocks in that order.
Write \\z\\ for the standardized residual and define

\\ \begin{aligned} z&=\frac{y-\mu}{s},&q&=\nu+z^2,\\
a&=\frac{\nu+1}{q},&w&=az^2. \end{aligned} \\

### F

The helper `log_t3` computes the cell log density. The loss sums the
negatives of these log densities.

\\ \begin{aligned} \ell={}&\log\Gamma\\\left(\frac{\nu+1}{2}\right)
-\log\Gamma\\\left(\frac{\nu}{2}\right)\\ &-\log
s-\frac{1}{2}\log(\nu\pi)-\frac{\nu+1}{2}\log(q/\nu),\\
F={}&-\sum\_{i,j}\ell\_{ij}. \end{aligned} \\

### G

With \\\psi\\ the digamma function, write
\\D=\psi((\nu+1)/2)-\psi(\nu/2)\\. The log-density score helpers
`dlog_t3_mu`, `dlog_t3_sigma` and `dlog_t3_nu` evaluate

\\ \begin{aligned} s\_\mu&=\frac{az}{s},\qquad s_s=\frac{w-1}{s},\\
s\_\nu&=\frac{1}{2}\left\[D-\log(q/\nu)+\frac{w-1}{\nu}\right\].
\end{aligned} \\

The factor \\a\\ downweights a large standardized residual in the
location score. The loss gradient is

\\ g=-(s\_\mu,s_s,s\_\nu)^\top. \\

`param` fills each block in column order and `G` packs its derivatives
in row order, which can permute derivatives of matrix-shaped inputs.

### dG

This method is missing from the prototype. For a direction
\\(\dot\mu,\dot s,\dot\nu)\\, first compute

\\ \begin{aligned} \dot z&=-\frac{\dot\mu+z\dot s}{s},&\dot
q&=\dot\nu+2z\dot z,\\ \dot a&=\frac{\dot\nu-a\dot q}{q},&\dot
w&=z^2\dot a+2az\dot z. \end{aligned} \\

With \\\psi_1\\ the trigamma function, the changes in the three scores
are

\\ \begin{aligned} \dot
D&=\frac{\dot\nu}{2}\left\[\psi_1\\\left(\frac{\nu+1}{2}\right)-\psi_1\\\left(\frac{\nu}{2}\right)\right\],\\
\dot s\_\mu&=(z\dot a+a\dot z-s\_\mu\dot s)/s,\\ \dot s_s&=(\dot
w-s_s\dot s)/s,\\ \dot s\_\nu&=\frac{1}{2}\left\[\dot D-\frac{\dot
q}{q}+\frac{\dot\nu+\dot w}{\nu} -\frac{(w-1)\dot\nu}{\nu^2}\right\].
\end{aligned} \\

Negating these three quantities gives the mathematical directional
gradient \\\dot g\\ without forming a dense three-by-three matrix.

### outcomes

The single scalar is the unscaled log likelihood across cells.

\\ \sum\_{i,j}\ell\_{ij}=-F. \\

The prototype exports no observation-level scores or information matrix.

Source file `src/estimators/loglik/t_loglik.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
