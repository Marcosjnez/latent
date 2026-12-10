# HEXACO personality items and scale scores from five samples

Personality item responses and scale scores from the industry, mooc,
fire, student and dutch samples. One row represents one respondent.

## Usage

``` r
hexaco
```

## Format

A data frame with 28,143 rows and 136 variables from five samples. The
first four columns are `sample`, `studyid`, `age` and `female`. The
study identifier names the source study. Age and the female indicator
are entirely missing in this version. Columns 5 to 104 contain the 100
HEXACO items. The remaining columns contain an intelligence variable,
facet scores and domain scores.

## Source

The HEXACO project data at <https://osf.io/72zp3/>.

## Examples

``` r
table(hexaco$sample)
#> 
#> industry     mooc     fire  student    dutch 
#>    20939     4286      941      647     1330 
fear_items <- c("hexemfea146", "hexemfea170", "hexemfea74", "hexemfea2")
mooc <- hexaco[hexaco$sample == "mooc", fear_items]
colMeans(mooc, na.rm = TRUE)
#> hexemfea146 hexemfea170  hexemfea74   hexemfea2 
#>    3.141391    3.052497    2.971769    2.708586 
```
