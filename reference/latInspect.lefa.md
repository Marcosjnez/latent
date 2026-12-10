# Inspect Fitted Exploratory Factor Analysis Objects

Inspect Fitted Exploratory Factor Analysis Objects

## Usage

``` r
# S3 method for class 'lefa'
latInspect(x, what = "est", sort = TRUE, ..., fit = x)
```

## Arguments

- x:

  Fitted model or collection of fitted models passed to the method.

- what:

  Character string identifying the requested component. Use `"lambda"`
  for rotated loadings, `"psi"` for the rotated factor covariance,
  `"rotation.matrix"` for the change of axes, and `"rotation.loss"` for
  the minimized rotation criterion. `"unrotated.lambda"` gives the
  extraction loadings and `"efa"` retrieves the fitted extraction model.

- sort:

  Logical. Sort/orient only the requested output; defaults to TRUE.

- ...:

  Additional arguments to the generic.

- fit:

  A fitted object inheriting from class `"lefa"`.

## Value

The selected rotated parameters, the extraction fit, or a component
inspected in the extraction fit.

## Details

A loading is a regression coefficient relating an indicator to a factor
in the measurement equation. With correlated factors, an indicator can
also correlate with another factor through their covariance. For
standardized factors the corresponding indicator–factor covariance
matrix is \\\Lambda\Phi\\, where \\\Lambda\\ and \\\Phi\\ are the
rotated loadings and factor covariance. Use the same display ordering
and signs when combining blocks.

## Examples

``` r
set.seed(1)
fit <- lefa(data = HolzingerSwineford1939[paste0("x", 1:6)],
            nfactors = 2L, se = FALSE)
L <- latInspect(fit, "lambda", sort = FALSE)[[1]]
Phi <- latInspect(fit, "psi", sort = FALSE)[[1]]
round(L %*% Phi, 2)
#>      F1    F2
#> x1 0.39 -0.61
#> x2 0.19 -0.46
#> x3 0.16 -0.74
#> x4 0.84 -0.29
#> x5 0.87 -0.18
#> x6 0.83 -0.33
```
