# Convert a Fitted lcfa Object to lavaan

Convert a Fitted lcfa Object to lavaan

## Usage

``` r
lcfa_to_lavaan(object, ...)
```

## Arguments

- object:

  A fitted object inheriting from class `"lcfa"`.

- ...:

  Additional arguments used only when rebuilding the lavaan scaffold.

## Value

A `"lavaan"` object populated with estimates and covariance information
from the fitted `"lcfa"` object.

## Details

This converter uses a lavaan scaffold to preserve lavaan's
parameter-table and model-matrix conventions. It depends on non-exported
lavaan constructors, so compatibility is checked at run time and a
descriptive error is returned when the installed lavaan version is
incompatible. For a conditional fit with `meanstructure = FALSE`, the
converter recovers the response intercepts at zero predictor values.
This requires joint sample means when the fit was obtained from a
covariance matrix. Conditional fits with `ordered = "yule"` can be
inspected with
[`latInspect()`](https://marcosjnez.github.io/latent/reference/latInspect.md).
The lavaan ordinal model uses polychoric associations. The conversion
represents the already fitted model in lavaan coordinates. For
continuous data the implied covariance is therefore preserved, including
the contribution of the residual covariance matrix.

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4")
converted <- lcfa_to_lavaan(fit)
original <- latInspect(fit, "implied")[[1]]
max(abs(lavaan::lavInspect(converted, "implied")$cov - original))
#> [1] 5.551115e-17
```
