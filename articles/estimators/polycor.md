# 

# Pairwise likelihood for ordinal thresholds and polychoric correlations

`src/estimators/correlation/polycor.h`

### Cell probabilities and loss

For each pair of ordinal variables the data supply a two-way table. A
cell of count $`n`$ corresponds to a rectangle
$`(a_L,a_U]\times(b_L,b_U]`$ under a standard bivariate normal
distribution with correlation $`\rho`$. `param` reads the correlation
matrix and the interior thresholds, attaches $`-\infty`$ and $`+\infty`$
to each threshold vector, and caches their univariate normal
probabilities.

Let $`\Delta h=h(a_U,b_U)-h(a_L,b_U)-h(a_U,b_L)+h(a_L,b_L)`$. With
$`\Phi_2`$ the bivariate normal CDF, the rectangle probability is
$`P=\Delta\Phi_2(\cdot,\cdot;\rho)`$. `F` adds the average negative
pairwise log likelihood

``` math
F=-\frac1N\sum_{\text{pairs}}\sum_{\text{cells with }n>0} n\log P .
```

Pair tables can use the same cases. Their sum is a composite likelihood.
The divisor in the optimizer is the supplied sample size $`N`$.

### How a correlation or a threshold changes a cell

The helper `poly_derivs` uses $`\partial_\rho P=\Delta\phi_2`$, with
$`\phi_2`$ the bivariate normal density. For a finite boundary $`t`$ of
the first variable define

``` math
d=\sqrt{1-\rho^2},\qquad z_U=(b_U-\rho t)/d,\qquad z_L=(b_L-\rho t)/d,\qquad
A=\phi(t)\{\Phi(z_U)-\Phi(z_L)\}.
```

Here $`\phi,\Phi`$ are the standard normal density and CDF.
$`\partial_t P`$ is $`+A`$ at an upper boundary and $`-A`$ at a lower
boundary. A threshold shared by adjacent cells therefore gains
probability on one side and loses it on the other. Exchanging the two
variables gives the other threshold derivatives.

Let $`u`$ collect the derivatives of $`P`$ with respect to the pair’s
correlation and finite thresholds. `G` adds $`-nu/(NP)`$ to the relevant
coordinates. It adds threshold contributions across all pairs sharing
the variable. In a full symmetric correlation matrix, each of the two
mirrored entries receives one half of the pair’s correlation gradient,
yielding the full derivative for a symmetric change.

### Directional gradient

In a supplied direction $`v`$, set $`\dot P=u^\top v`$. `poly_dderivs`
and `dG` add the cell’s Hessian action

``` math
-\frac nN\left(\frac{\dot u}{P}-\frac{u\,\dot P}{P^2}\right).
```

For the correlation component, $`\dot u_\rho=\Delta\dot\phi_2`$. At a
finite corner $`(x,y)`$, writing $`C=1-\rho^2`$,

``` math
\frac{\dot\phi_2}{\phi_2}=
-\frac{x-\rho y}{C}\dot x-\frac{y-\rho x}{C}\dot y+
\left\{\frac{\rho}{C}+
\frac{xy(1+\rho^2)-\rho(x^2+y^2)}{C^2}\right\}\dot\rho .
```

For a threshold component use the same upper or lower sign as above. At
either bound $`b`$ with $`z=(b-\rho t)/d`$, the boundary and density
changes are

``` math
\begin{aligned}
\dot z&=(\dot b-t\dot\rho-\rho\dot t)/d+z\rho\dot\rho/C,\\
\dot A&=-t\dot t\,A+\phi(t)\{\phi(z_U)\dot z_U-\phi(z_L)\dot z_L\}.
\end{aligned}
```

The infinite endpoints are fixed. Their density terms vanish by limits.
The interior formulas require $`|\rho|<1`$. The derivative routines
floor probability denominators at $`10^{-16}`$ while retaining the
unfloored analytic probability derivatives. `F` takes a numerically
truncated logarithm. Consequently these derivatives describe the smooth
interior objective away from numerical truncation.

`outcomes` returns the **unscaled** loss $`NF`$, the composite log
likelihood $`-NF`$, the working correlation matrix, the threshold
vectors including infinite endpoints, and their univariate normal
probabilities.
