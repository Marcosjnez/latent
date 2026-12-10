# Base Class for Fitted Latent Models

The `"latent"` class provides the common representation used by fitted
latent-variable models that share the generic derivative and covariance
infrastructure of latent.

## Details

The model-specific subclasses inherit the slots of this class. Multistep
models propagate uncertainty from earlier fits through deterministic
steps. Multistage models also account for sampling variation from the
new estimation stage.

## Slots

- `version`:

  Character string containing the package version used to fit the model.

- `call`:

  Original model-fitting call.

- `timing`:

  Numeric vector containing optimization timing information.

- `dataList`:

  List containing processed data and model-specific data objects.

- `modelInfo`:

  List containing parameter structures, transformations, estimators,
  manifolds, and optimizer controls.

- `Optim`:

  List containing raw optimization results.

- `parameters`:

  List containing fitted model parameters.

- `transformed_pars`:

  List containing transformed parameter estimates.

- `uncertainty`:

  List containing the labeled covariance matrix `vcov` and standard
  errors `se` in native parameter order. The entries `H`, `B`, and `C`
  hold the curvature, variance contribution and cross-derivative
  matrices used by the inference method, with `NULL` for inapplicable
  entries. The slot is empty when uncertainty has not been computed.
  Factor-score predictions store covariance blocks by group and response
  pattern.

- `extra`:

  List containing fitted models from previous estimation steps or other
  model-specific information.

## See also

[`hessian`](https://marcosjnez.github.io/latent/reference/hessian.md),
[`jacobian`](https://marcosjnez.github.io/latent/reference/jacobian.md),
[`constraints_derivs`](https://marcosjnez.github.io/latent/reference/constraints_derivs.md),
[`vcov`](https://rdrr.io/r/stats/vcov.html)

## Examples

``` r
fit <- pois_reg(c(1, 2, 3, 2), se = TRUE)
fit@parameters$beta          # Log mean count
#>                    Y1
#> (Intercept) 0.6931472
fit@transformed_pars$lambda  # Mean count on the response scale
#>      Y1
#> [1,]  2
#> [2,]  2
#> [3,]  2
#> [4,]  2
fit@uncertainty$se           # Standard error on the coefficient scale
#> beta[1,1] 
#> 0.3535534 
```
