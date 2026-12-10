# Print mixed latent class profile plots

Redraws the base R plots stored in a mixed latent class profile object.

## Usage

``` r
# S3 method for class 'llca_plots'
print(x, ...)
```

## Arguments

- x:

  An object of class `"llca_plots"`.

- ...:

  Additional arguments. Currently unused.

## Value

The input object, invisibly.

## Examples

``` r
profiles <- list(score = rbind(mean = c(2, 5), stdv = c(1, 1)),
                 answer = rbind(no = c(0.7, 0.2), yes = c(0.3, 0.8)))
profiles <- reshape_lca_mixed(profiles, list(gaussian = "score",
                                            multinomial = "answer"))
plots <- plot_lca_mixed(profiles)


print(plots)


```
