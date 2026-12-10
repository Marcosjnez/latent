# Nine cognitive tests in two schools

Test scores of seventh- and eighth-grade pupils in the Pasteur and
Grant-White schools. The nine tests are commonly used to illustrate a
three-factor model for visual ability, verbal ability and processing
speed.

## Usage

``` r
HolzingerSwineford1939
```

## Format

A data frame with 301 rows and 15 variables:

- id:

  Student identifier.

- sex, school, grade:

  Sex, school, and grade level.

- ageyr, agemo:

  Age in years and additional months.

- x1, x2, x3, x4, x5, x6, x7, x8, x9:

  Scores on the nine cognitive tests.

## Source

The `HolzingerSwineford1939` data distributed with lavaan, from the
study by Holzinger and Swineford (1939).

## Examples

``` r
table(HolzingerSwineford1939$school)
#> 
#> Grant-White     Pasteur 
#>         145         156 
cor(HolzingerSwineford1939[c("x1", "x2", "x3")])
#>           x1        x2       x3
#> x1 1.0000000 0.2973455 0.440668
#> x2 0.2973455 1.0000000 0.339849
#> x3 0.4406680 0.3398490 1.000000
```
