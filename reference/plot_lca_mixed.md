# Plot mixed indicator profiles

Draws the appropriate base R profile plot for each available indicator
family.

## Usage

``` r
plot_lca_mixed(mixed_data, variables = NULL, ...)
```

## Arguments

- mixed_data:

  List produced by
  [`reshape_lca_mixed()`](https://marcosjnez.github.io/latent/reference/reshape_lca_mixed.md).

- variables:

  Optional character vector selecting indicators to plot.

- ...:

  Additional arguments for the Gaussian and multinomial plotting
  functions.

## Value

An object of class `"llca_plots"`, invisibly. The object stores the data
and plotting arguments and can be printed to redraw the plots.

## Details

If only one indicator family is available, one plot is drawn. For mixed
models, the Gaussian and multinomial plots are drawn sequentially as two
pages on the active graphics device.

## Examples

``` r
profiles <- list(score = rbind(mean = c(2, 5), stdv = c(1, 1)),
                 answer = rbind(no = c(0.7, 0.2), yes = c(0.3, 0.8)))
profiles <- reshape_lca_mixed(profiles, list(gaussian = "score",
                                            multinomial = "answer"))
plot_lca_mixed(profiles)


```
