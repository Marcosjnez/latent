# Four binary indicators of universalistic and particularistic values

Responses of 216 people to four questions on social values. The binary
indicators are suitable for latent class or tetrachoric correlation
examples.

## Usage

``` r
values
```

## Format

A data frame with 216 rows and four variables:

- A, B, C, D:

  Responses to the four items, each coded 1 or 2.

## Source

The `values` data distributed with poLCA.

## Examples

``` r
with(values, table(A, B))
#>    B
#> A    1  2
#>   1 33 12
#>   2 75 96
colMeans(values == 2)
#>         A         B         C         D 
#> 0.7916667 0.5000000 0.5138889 0.3101852 
```
