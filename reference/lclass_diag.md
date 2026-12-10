# Classification Diagnostics for Latent Class Analysis

Computes various classification diagnostics from a fitted latent class
model.

## Usage

``` r
lclass_diag(
  x,
  digits = 4,
  type = c("Entropy", "AvePP", "Mostlikely.Class", "Sum.Mostlikely"),
  ...
)
```

## Arguments

- x:

  An object of class `"llca"` from the latent package.

- digits:

  Number of decimal places to use for rounding (default = 4).

- type:

  Character vector specifying which diagnostics to compute. Available
  options:

  - `"Entropy"` Entropy-based \\R^2\\ (classification uncertainty).

  - `"AvePP"` Average posterior probability for each class.

  - `"OCC"` Odds of Correct Classification.

  - `"Overall.Misclassification"` Overall misclassification rate.

  - `"Misclassification.per.class"` Misclassification rate per true
    class.

  - `"Sum.Posterior"` Class proportions based on posterior sums.

  - `"Sum.Mostlikely"` Class proportions based on modal assignment.

  - `"Mostlikely.Class"` Classification probabilities (latent class by
    assigned class).

  - `"Avg.Mostlikely"` Average posterior probabilities by assigned
    class.

  - `"all"` A convenience shortcut to request all of the above.

- ...:

  Additional arguments passed to `latInspect` or `getfit`.

## Value

An object of class `"lclassd"`, a list containing the requested
diagnostics.

## Details

Let \\R\\ be the pattern-by-class matrix of posterior probabilities,
\\M\\ its modal assignment matrix (one in the winning column), and \\W\\
the diagonal matrix of pattern frequencies. Then \\N=M^\top W R\\ has
assigned classes in rows and latent classes in columns. The package uses
the first maximizing class when there is a tie. Row-normalizing \\N\\
gives `Avg.Mostlikely`. Row-normalizing its transpose gives
`Mostlikely.Class`. The overall expected misclassification rate is
\\1-\mathrm{tr}(N)/\sum_i w_i\\. The entries use fitted posterior
probabilities as the class weights. For temporal fits, see
[`latInspect.llca`](https://marcosjnez.github.io/latent/reference/latInspect.llca.md)
for state classification.

## Examples

``` r
set.seed(17)
fit <- lca(gss82, nclasses = 2L,
           multinomial = c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT"),
           control = list(rstarts = 1L, cores = 1L))
diagnostics <- lclass_diag(fit, type = c("AvePP", "Mostlikely.Class"))
diagnostics$Mostlikely.Class
#>           assigned.1 assigned.2
#> avgprob.1     0.9568     0.0432
#> avgprob.2     0.2147     0.7853
```
