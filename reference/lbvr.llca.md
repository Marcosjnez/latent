# Local bivariate residuals for latent class analysis

Computes pairwise residual diagnostics for the indicators of a fitted
latent class model. Different diagnostics are used for pairs of Gaussian
indicators, pairs of multinomial indicators, and mixed
Gaussian-multinomial pairs.

## Usage

``` r
# S3 method for class 'llca'
lbvr(x, digits = 4L, ...)
```

## Arguments

- x:

  A fitted object of class `"llca"`.

- digits:

  A non-negative integer indicating the number of decimal places used to
  round the returned matrices and summary table. The default is `4L`.

- ...:

  Additional arguments reserved for other methods.

## Value

An object of class `"lbvr"`, consisting of a list with the following
components:

- residual_matrix:

  A symmetric matrix containing the standardized pairwise diagnostic.

- raw_residual_matrix:

  A symmetric matrix containing the raw residual score for the pair's
  indicator types.

- pvalue_matrix:

  A symmetric matrix containing the corresponding p-values.

- r_mat:

  A symmetric matrix containing the correlation-like effect sizes.

- rmsr:

  The root mean square of the upper-triangular values of `r_mat`.

- res_tab:

  A data frame with one row per indicator pair and columns `pair`,
  `raw_residual`, `statistic`, `p_value`, `r`, `var_types`, and `test`.
  Rows are ordered by the absolute value of `r`.

## Details

The function evaluates every pair of measurement indicators. Covariates
and distal outcomes are not included. Pairwise complete observations are
used for each diagnostic.

For two Gaussian indicators, the standardized diagnostic is the Pearson
correlation between their posterior-weighted residuals. The raw residual
is obtained with the LatentGold-style score calculation implemented in
[`latentgold_cont_cont_bvr()`](https://marcosjnez.github.io/latent/reference/latentgold_cont_cont_bvr.md).

For two multinomial indicators, the function compares the observed
cross-classification table with the model-implied table. It reports the
maximum absolute standardized residual, the overall Pearson chi-squared
p-value, the difference between the observed and expected Cramer's V
values, and the raw residual score used by the package.

For a Gaussian and a multinomial indicator, the function reports the
maximum absolute category-specific Z-score of the Gaussian residuals,
the p-value from a one-way ANOVA, and its correlation ratio \\\eta\\.
For \\n\\ pairwise complete observations and \\L\\ observed categories,
the raw score is \\n\eta^2/(L-1)\\ when defined.

Indicator pairs already included as residual dependencies in the fitted
model are assigned a residual of zero, a p-value of one, and an effect
size of zero.

## Calculating the residuals

For a Gaussian indicator \\j\\, the case-level residual is
\\e\_{ij}=y\_{ij}-\sum_k r\_{ik}\mu\_{jk}\\, where \\r\_{ik}\\ is the
posterior probability of class \\k\\. A continuous pair is summarized by
the sample correlation of its two residual vectors.

For two categorical indicators let \\P\\ and \\Q\\ have response
categories as rows and classes as columns. With \\n\\ complete pairs and
mean fitted prior proportions \\\pi\\, the expected table under local
independence is \$\$E=nP\\\mathrm{diag}(\pi)\\Q^\top.\$\$ The largest
absolute cell residual summarizes the worst discrepancy. The p-value
uses the sum of all squared Pearson cell residuals. The observed tables
and residual correlations count retained rows. The model's averaging of
prior class proportions uses the fitted weights. These pairwise
diagnostics are implemented for cross-sectional models.

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
residuals <- lbvr(fit)
residuals$res_tab
#>                   pair raw_residual statistic p_value       r
#> 1 UNDERSTA.vs.COOPERAT      58.4761    6.9510  0.0000  0.2717
#> 2 ACCURACY.vs.UNDERSTA       1.7108    0.8388  0.1909 -0.0322
#> 3  PURPOSE.vs.UNDERSTA       0.3847    0.4766  0.6807 -0.0193
#> 4 ACCURACY.vs.COOPERAT       0.4147    0.6301  0.6606 -0.0147
#> 5  PURPOSE.vs.ACCURACY       0.1070    0.3310  0.8985  0.0069
#> 6  PURPOSE.vs.COOPERAT       0.2164    0.6036  0.9294  0.0011
#>                 var_types         test
#> 1 multinomial-multinomial Pearson chi2
#> 2 multinomial-multinomial Pearson chi2
#> 3 multinomial-multinomial Pearson chi2
#> 4 multinomial-multinomial Pearson chi2
#> 5 multinomial-multinomial Pearson chi2
#> 6 multinomial-multinomial Pearson chi2
```
