# Additional datasets for latent variable models

Individual survey and achievement records and summary statistics for
multitrait-multimethod analyses.

## Usage

``` r
ESS_datLCA
hs_academic
icases
mtmm
```

## Format

- `ESS_datLCA`:

  A data frame of 18,060 European Social Survey respondents. The first
  eight columns are political participation indicators coded 1 or 2. The
  remaining columns give gender (`gndr`), age (`agea`) and country
  (`cntry`).

- `hs_academic`:

  A data frame of 500 students with four binary school history
  indicators (`hm`, `he`, `voc`, `nocol`) and achievement scores (`ach9`
  through `ach12`) for grades 9 through 12.

- `icases`:

  A data frame of 28,143 respondents with 136 variables from the five
  HEXACO samples. The `sample` column is a character vector. See
  [`hexaco`](https://marcosjnez.github.io/latent/reference/hexaco.md)
  for the item and scale layout.

- `mtmm`:

  A list of summaries for `ABCD`, `HBN`, `NICHD_Grade6` and
  `NICHD_Age15`. Each entry contains variable-specific sample sizes
  (`N`), means (`Mean`), standard deviations (`SD`), a correlation
  matrix (`R`) and a covariance matrix (`S`).

## Examples

``` r
table(ESS_datLCA$cntry)
#> 
#>   BG   CZ   EE   FI   FR   HR   HU   LT   SI   SK 
#> 2718 2476 1542 1577 1977 1592 1849 1659 1252 1418 
colMeans(hs_academic[paste0("ach", 9:12)], na.rm = TRUE)
#>       ach9      ach10      ach11      ach12 
#> -0.9865968 -0.9928500 -0.4641125 -0.5082292 
table(icases$sample)
#> 
#>    dutch     fire industry     mooc  student 
#>     1330      941    20939     4286      647 
mtmm$ABCD$R[1:3, 1:3]
#>       IMATc FFINc CONCc
#> IMATc 1.000 0.221 0.279
#> FFINc 0.221 1.000 0.377
#> CONCc 0.279 0.377 1.000
```
