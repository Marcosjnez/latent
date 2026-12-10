# Six annual assessments of adolescent empathy

Simulated longitudinal data for 467 adolescents. Each row represents one
adolescent, with one score per subscale at each of six annual
assessments.

## Usage

``` r
empathy
```

## Format

A data frame with 467 rows and 13 variables:

- ec1, ec2, ec3, ec4, ec5, ec6:

  Empathic concern subscale means at waves 1 through 6.

- pt1, pt2, pt3, pt4, pt5, pt6:

  Perspective taking subscale means at waves 1 through 6.

- sex:

  Sex, recorded as a factor with levels F and M.

## Source

The `empathy` dataset in tidySEM, based on Van Lissa et al. (2014),
[doi:10.1007/s10964-014-0152-5](https://doi.org/10.1007/s10964-014-0152-5)
.

## Examples

``` r
colMeans(empathy[paste0("ec", 1:6)])
#>      ec1      ec2      ec3      ec4      ec5      ec6 
#> 2.601420 2.872997 3.028924 3.063102 3.327006 3.478716 
cor(empathy$ec1, empathy$ec6)
#> [1] 0.3196139
```
