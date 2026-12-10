# Clinical indicators in a prostate cancer example

Clinical measurements and coded indicators for 475 patients. The
continuous measurements and categorical indicators can be used together
in a latent class model.

## Usage

``` r
cancer
```

## Format

A data frame with 475 rows and 13 variables:

- Age, WeightIndex, PerformanceRating:

  Patient age, weight index, and performance rating.

- CardiovascularDiseaseHistory, ElectrocardiogramCode:

  Cardiovascular history and electrocardiogram code.

- SystolicBloodPressure, DiastolicBloodPressure:

  Blood pressure measurements.

- SerumHaemoglobin, SerumProstaticAcidPhosphatase:

  Serum measurements.

- SizePrimaryTumor, TumorStage:

  Primary tumor size and stage.

- BoneMethasatases, Covariate_BoneMethasatases:

  Two identical copies of the bone metastasis indicator, both coded 1 or
  2.

## Examples

``` r
with(cancer, table(PerformanceRating, BoneMethasatases))
#>                  BoneMethasatases
#> PerformanceRating   1   2
#>                 1 371  57
#>                 2  23   9
#>                 3   4   9
#>                 4   0   2
colMeans(cancer[c("Age", "WeightIndex")])
#>         Age WeightIndex 
#>    71.55579    99.01474 
```
