# Saturated Multivariate-Normal Moments with Incomplete Data

Estimate an unrestricted vector of means and variance-covariance matrix
by maximizing the multivariate-normal observed-data likelihood.
Missing-data patterns are represented internally by their means,
covariance matrices, and frequencies, but only one global mean vector
and covariance matrix are estimated per substantive group.

## Usage

``` r
lmvnorm(data, group = NULL, variables = NULL,
        se = TRUE, do.fit = TRUE, message = FALSE,
        control = NULL, ...)
```

## Arguments

- data:

  A data frame or numeric matrix containing the observed variables.

- group:

  Optional character string identifying a grouping variable.

- variables:

  Optional character vector of observed-variable names, or a list
  containing one character vector per group. If `NULL`, all numeric
  columns other than the grouping variable are used.

- se:

  Logical or character. `TRUE`, `"standard"`, and `"information"`
  compute the information covariance matrix. `FALSE` skips its
  computation. Robust covariance estimation is not yet implemented for
  this estimator.

- do.fit:

  Logical. If `FALSE`, return the prepared but unfitted `"latent"`
  object.

- message:

  Logical. Print progress messages.

- control:

  Optional list of optimizer controls. Custom starting values may be
  supplied through `control$start`.

- ...:

  Additional arguments reserved for future extensions.

## Value

An S4 object of class `"latent"`. Its public parameter blocks are named
`means` and `S` for a single group, with group suffixes for multiple
groups. The joint finite-sample covariance of all estimated moments is
stored in `fit@uncertainty$vcov`.

## Details

Within a group, an observation is modeled as multivariate normal with
mean vector \\\mu\\ and covariance matrix \\\Sigma\\. A person
contributes only the marginal density of their observed variables.
Consider a missingness pattern with \\p\\ observed variables and \\n\\
rows. Write \\V\\ for the corresponding submatrix of \\\Sigma\\ and
\\d\\ for the difference between the pattern mean and the corresponding
subvector of \\\mu\\. If \\S\\ is the covariance of those rows with
divisor \\n\\, their contribution to the loss is
\$\$\frac{n}{2}\left\[p\log(2\pi)+\log\|V\|+ \mathrm{tr}(V^{-1}S)+d^\top
V^{-1}d\right\].\$\$ A singleton pattern has \\S=0\\. In a complete
group this gives the ordinary sample mean and the covariance matrix with
divisor \\n\\.

The objective sums these losses over patterns and groups. Each group has
its own moments. A row missing all its modeled variables is omitted.
Within each group, every variable needs at least two observations and
positive observed variance, and every pair must be observed together at
least once. Standard errors are based on the inverse Hessian of the
summed negative log likelihood, treating the observed pattern statistics
as data.

## See also

[`lmean`](https://marcosjnez.github.io/latent/reference/lmean.md),
[`lpearson`](https://marcosjnez.github.io/latent/reference/lpearson.md),
[`lcfa`](https://marcosjnez.github.io/latent/reference/lcfa.md)

## Examples

``` r
X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
X$x1[1:10] <- NA
fit <- lmvnorm(X)
fit@transformed_pars$means
#>     intrcpt
#> x1 4.940005
#> x2 6.088040
#> x3 2.250415
fit@transformed_pars$S
#>           x1        x2        x3
#> x1 1.3664600 0.4182136 0.5665603
#> x2 0.4182136 1.3817839 0.4510639
#> x3 0.5665603 0.4510639 1.2748649
fit@uncertainty$se
#> means[1,1] means[2,1] means[3,1]     S[1,1]     S[2,1]     S[3,1]     S[2,2] 
#> 0.06829486 0.06775429 0.06508019 0.11303767 0.08357829 0.08358322 0.11263461 
#>     S[3,2]     S[3,3] 
#> 0.08079847 0.10391923 
```
