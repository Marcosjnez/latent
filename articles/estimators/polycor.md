# 

# Pairwise likelihood for ordinal thresholds and polychoric correlations

For each pair of ordinal variables the data supply a two-way table. A
cell of count \\n\\ corresponds to a rectangle
\\(a_L,a_U\]\times(b_L,b_U\]\\ under a standard bivariate normal
distribution with correlation \\\rho\\.

### param

Read the correlation matrix and interior thresholds, attach \\-\infty\\
and \\+\infty\\ to each threshold vector, and cache their univariate
normal probabilities. For any bivariate function \\h\\, define the
rectangle difference

\\ \begin{aligned} \Delta h={}&h(a_U,b_U)-h(a_L,b_U)\\
&-h(a_U,b_L)+h(a_L,b_L). \end{aligned} \\

With \\\Phi_2\\ the bivariate normal CDF, the rectangle probability is

\\ P=\Delta\Phi_2(\cdot,\cdot\\;\rho). \\

### F

The average negative pairwise log likelihood is

\\ F=-\frac{1}{N}\sum\_{\text{pairs}}\sum\_{\text{cells with }n\>0}
n\log P. \\

Pair tables can use the same cases. Their sum is a composite likelihood.
The divisor in the optimizer is the supplied sample size \\N\\.

### G

The helper `poly_derivs` uses \\\partial\_\rho P=\Delta\phi_2\\, with
\\\phi_2\\ the bivariate normal density. For a finite boundary \\t\\ of
the first variable define

\\ \begin{aligned} d&=\sqrt{1-\rho^2},\\ z_U&=\frac{b_U-\rho
t}{d},\qquad z_L=\frac{b_L-\rho t}{d},\\
A&=\phi(t)\\\Phi(z_U)-\Phi(z_L)\\. \end{aligned} \\

Here \\\phi,\Phi\\ are the standard normal density and CDF. The
derivative \\\partial_t P\\ is \\+A\\ at an upper boundary and \\-A\\ at
a lower boundary. A threshold shared by adjacent cells therefore gains
probability on one side and loses it on the other. Exchanging the two
variables gives the other threshold derivatives.

Let \\u\\ collect the derivatives of \\P\\ with respect to the pair’s
correlation and finite thresholds. The cell contribution is

\\ g\_{\mathrm{cell}}=-\frac{n}{N}\frac{u}{P}. \\

Threshold contributions accumulate across all pairs sharing the
variable. In a full symmetric correlation matrix, each of the two
mirrored entries receives one half of the pair’s correlation gradient,
yielding the full derivative for a symmetric change.

### dG

In a supplied direction \\v\\, set \\\dot P=u^\top v\\. The helper
`poly_dderivs` supplies the probability derivatives for the cell’s
Hessian action.

\\ \dot g\_{\mathrm{cell}}=-\frac{n}{N}\left(\frac{\dot
u}{P}-\frac{u\\\dot P}{P^2}\right). \\

For the correlation component, \\\dot u\_\rho=\Delta\dot\phi_2\\. At a
finite corner \\(x,y)\\, writing \\C=1-\rho^2\\,

\\ \begin{aligned} \frac{\dot\phi_2}{\phi_2} &=-\frac{x-\rho y}{C}\dot
x-\frac{y-\rho x}{C}\dot y\\ &\quad+\left\\\frac{\rho}{C}+
\frac{xy(1+\rho^2)-\rho(x^2+y^2)}{C^2}\right\\\dot\rho. \end{aligned} \\

For a threshold component use the same upper or lower sign as above. At
either bound \\b\\ with \\z=(b-\rho t)/d\\, the boundary and density
changes are

\\ \begin{aligned} \dot z&=\frac{\dot b-t\dot\rho-\rho\dot
t}{d}+\frac{z\rho\dot\rho}{C},\\ \dot A&=-t\dot
t\\A+\phi(t)\\\phi(z_U)\dot z_U-\phi(z_L)\dot z_L\\. \end{aligned} \\

The infinite endpoints are fixed. Their density terms vanish by limits.
The interior formulas require \\\|\rho\|\<1\\. The derivative routines
floor probability denominators at \\10^{-16}\\ while retaining the
unfloored analytic probability derivatives. `F` takes a numerically
truncated logarithm. Consequently these derivatives describe the smooth
interior objective away from numerical truncation.

### outcomes

The estimator reports the **unscaled** loss and composite log
likelihood.

\\ \mathrm{loss}=NF,\qquad \mathrm{loglik}=-NF. \\

It also returns the working correlation matrix, the threshold vectors
including infinite endpoints, and their univariate normal probabilities.

Source file `src/estimators/correlation/polycor.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
