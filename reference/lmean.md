# Sample Means

Estimate the sample means of a set of observed variables and their
asymptotic covariance matrix.

## Usage

``` r
lmean(data, model = NULL, std.ov = FALSE, se = TRUE,
      do.fit = TRUE, message = FALSE,
      control = NULL, ...)
```

## Arguments

- data:

  A data frame or matrix containing numeric observed variables. Column
  names are required and are used as the observed-variable labels.

- model:

  Optional model specification reserved for internal model setup.

- std.ov:

  Logical. If `TRUE`, the observed variables are treated as standardized
  and all mean parameters are fixed to zero. Their asymptotic covariance
  matrix and standard errors are consequently also zero.

- se:

  Logical. Compute and store the sampling covariance matrix. When
  `FALSE`, `uncertainty` remains empty and the object is marked as a
  fixed computational statistic rather than an uncertainty source.

- do.fit:

  Logical. If `TRUE`, compute the sample means. If `FALSE`, return the
  prepared but unfitted `"latent"` object.

- message:

  Logical. Print progress messages during estimation.

- control:

  Optional list of internal control parameters. Custom starting values
  can be supplied through `control$start`.

- ...:

  Additional arguments reserved for future extensions.

## Value

An S4 object of class `"latent"`. The object contains the processed data
in `dataList`, the parameter and model structures in `modelInfo`, the
estimated means in `Optim`, sampling uncertainty in `uncertainty`, and
the parameter-shaped results in `parameters` and `transformed_pars`.

## Details

One row represents one independent observation. For variable \\j\\, let
\\O_j\\ be the rows with observed values and \\n_j\\ their number. The
estimate is \\\bar{x}\_j = \sum\_{i\in O_j} x\_{ij}/n_j\\. With complete
data the sampling covariance of the vector of means is \\S/n\\, where
\\S\\ is the covariance matrix with divisor \\n-1\\.

With missing data, let \\n\_{jk}\\ be the number of rows observed on
both variables. Compute \\s\_{jk}\\ by summing
\\(x\_{ij}-\bar{x}\_j)(x\_{ik}-\bar{x}\_k)\\ over those rows and
dividing by \\n\_{jk}-1\\. The covariance of the two estimated means is
\\n\_{jk}s\_{jk}/(n_j n_k)\\. Centering uses each variable's own
available mean. An entry with fewer than two shared observations is set
to zero. Standard errors are the square roots of the diagonal.

When `std.ov = TRUE`, the mean parameters are fixed to zero rather than
estimated. This is the appropriate mean structure for standardized
observed variables. Because these values are fixed, their
variance-covariance matrix and standard errors are set to zero.

The estimates and their joint covariance can serve as inputs to a later
estimation step.

## See also

[`lpearson`](https://marcosjnez.github.io/latent/reference/lpearson.md),
[`lmvnorm`](https://marcosjnez.github.io/latent/reference/lmvnorm.md)

## Examples

``` r
X <- HolzingerSwineford1939[c("x1", "x2", "x3")]
fit <- lmean(X)
fit@transformed_pars$means
#>     intrcpt
#> x1 4.935770
#> x2 6.088040
#> x3 2.250415
vcov(fit)
#>             means[1,1]  means[2,1]  means[3,1]
#> means[1,1] 0.004527899 0.001357904 0.001932998
#> means[2,1] 0.001357904 0.004605946 0.001503546
#> means[3,1] 0.001932998 0.001503546 0.004249550
all.equal(unname(vcov(fit)), unname(cov(X) / nrow(X)))
#> [1] TRUE
```
