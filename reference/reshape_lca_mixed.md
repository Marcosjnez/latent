# Reshape class-conditional indicator profiles

Divides class-conditional indicator profiles into multinomial and
Gaussian components and converts them into long data frames suitable for
plotting.

## Usage

``` r
reshape_lca_mixed(item_output, item_types)
```

## Arguments

- item_output:

  Named list of class-conditional indicator matrices, obtained by
  requesting `"item"` from
  [`latInspect()`](https://marcosjnez.github.io/latent/reference/latInspect.md).

- item_types:

  Named list containing the character vectors `multinomial` and
  `gaussian`. An optional `mvgaussian` component is combined with
  `gaussian`.

## Value

A list with the following components:

- multinomial:

  A data frame with columns `variable`, `response`, `class`, and
  `probability`.

- gaussian:

  A data frame with columns `variable`, `class`, `mean`, and `sd`.

## Examples

``` r
profiles <- list(score = rbind(mean = c(2, 5), stdv = c(1, 1)),
                 answer = rbind(no = c(0.7, 0.2), yes = c(0.3, 0.8)))
profiles <- reshape_lca_mixed(profiles, list(gaussian = "score",
                                            multinomial = "answer"))
profiles$gaussian
#>   variable   class mean sd
#> 1    score Class 1    2  1
#> 2    score Class 2    5  1
profiles$multinomial
#>   variable response   class probability
#> 1   answer       no Class 1         0.7
#> 2   answer      yes Class 1         0.3
#> 3   answer       no Class 2         0.2
#> 4   answer      yes Class 2         0.8
```
