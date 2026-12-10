# Attitudes toward survey participation in the 1982 General Social Survey

Interview responses and respondent characteristics from the 1982 General
Social Survey. This version has four categorical interview indicators
and additional demographic variables.

## Usage

``` r
gss82
```

## Format

A data frame with 1,644 rows and 10 variables:

- ID:

  Respondent identifier.

- ACCURACY, COOPERAT, UNDERSTA, PURPOSE:

  Interview items on accuracy, cooperation, understanding and purpose.
  `PURPOSE` includes explicit response levels `"NAP"`, `"DK"` and
  `"NA"`.

- RACE, SEX, EDUCR, MARITAL, AGE:

  Race, sex, education category, marital status, and age.

## Source

General Social Survey, 1982, NORC at the University of Chicago.

## Examples

``` r
with(gss82, table(COOPERAT, UNDERSTA))
#>                    UNDERSTA
#> COOPERAT            Good Fair/Poor
#>   interested        1137       215
#>   cooperative        133       103
#>   Impatient,Hostile   24        32
levels(gss82$PURPOSE)
#> [1] "NAP"                 "GOOD PURPOSE"        "DEPENDS"            
#> [4] "WASTE OF TIME AND $" "DK"                  "NA"                 
```
