# Inspect Latent Model Results

Inspect Latent Model Results

## Usage

``` r
latInspect(x, ..., sort = TRUE, polish = FALSE)

# S3 method for class 'latent'
latInspect(
  x,
  what = "est",
  sort = TRUE,
  ...,
  fit = x,
  parameters = NULL,
  digits = 4L
)
```

## Arguments

- x:

  A fitted latent model or collection of latent class models.

- ...:

  Arguments passed to the inspection method, including `what`.

- sort:

  Logical. Apply factor ordering/sign orientation or class ordering to
  the requested output. Defaults to TRUE. FALSE returns native outputs.

- polish:

  Logical. If TRUE, print HMM transition probabilities with descriptive
  headings. For posterior transitions the headings identify the
  trajectory and the two observation times. Defaults to FALSE.

- what:

  Character string identifying the requested component.

- fit:

  A fitted latent model. This method also handles lrotate results, which
  inherit from `"latent"` or `"multistep"`.

- parameters:

  Optional native parameter labels or list of label templates for
  inspecting uncertainty, tables, or a Jacobian.

- digits:

  Number of decimal places for the combined parameter table. Use `NULL`
  for full precision.

## Value

The requested model component, without altering `x`.

## Details

Sorting never modifies the supplied object, its optimizer coordinates,
or its model information. All uncertainty calculations use the native
fit. `what = "structures"` returns the estimate and template structures;
`"param"` and `"trans"` return the corresponding label templates.
`"labels"` has the layout of `"est"` with original labels. The actual
transformed-estimate slot is named `transformed_pars`. See
[`sort_latent()`](https://marcosjnez.github.io/latent/reference/sort_latent.md)
for the ordering and sign conventions. Unrotated requests keep native
source coordinates. Standard errors are never negated; inspected
covariance matrices receive both axis signs. A shared label with
opposite display signs can occur twice in an inspected covariance
matrix, without inventing new labels. Previously saved objects using
constructor-side sorting should be refitted. `"vcov"` and `"se"` return
uncertainty for the reported parameters. `"parameter_table"` combines
estimates and standard errors and `"table_se"` arranges standard errors
in the parameter blocks. `"table"` is also accepted except for latent
class models, where it denotes the response-pattern table. `"jacobian"`
(or `"jacob"`) computes the dependency Jacobian in native transformation
coordinates.

## See also

[`latInspect.llca`](https://marcosjnez.github.io/latent/reference/latInspect.llca.md),
[`latInspect.lcfa`](https://marcosjnez.github.io/latent/reference/latInspect.lcfa.md),
[`latInspect.lefa`](https://marcosjnez.github.io/latent/reference/latInspect.lefa.md),
[`sort_latent`](https://marcosjnez.github.io/latent/reference/sort_latent.md)

## Examples

``` r
fit <- lcfa(data = HolzingerSwineford1939,
            model = "visual =~ x1 + x2 + x3 + x4")
latInspect(fit, "lambda")
#> $lambda
#>       visual
#> x1 1.0000000
#> x2 0.5466191
#> x3 0.7042751
#> x4 0.5401805
#> 
latInspect(fit, "theta")
#> $theta
#>           x1       x2        x3       x4
#> x1 0.5271013 0.000000 0.0000000 0.000000
#> x2 0.0000000 1.133407 0.0000000 0.000000
#> x3 0.0000000 0.000000 0.8625519 0.000000
#> x4 0.0000000 0.000000 0.0000000 1.108103
#> 
latInspect(fit, "table_se")
#> $lambda
#>        visual
#> x1 0.00000000
#> x2 0.12432030
#> x3 0.13203388
#> x4 0.09448823
#> 
#> $alpha
#>        intrcp
#> visual      0
#> 
#> $theta
#>           x1        x2        x3         x4
#> x1 0.1459018 0.0000000 0.0000000 0.00000000
#> x2 0.0000000 0.1089382 0.0000000 0.00000000
#> x3 0.0000000 0.0000000 0.1019667 0.00000000
#> x4 0.0000000 0.0000000 0.0000000 0.09952662
#> 
#> $psi
#>           visual
#> visual 0.1727872
#> 
#> $nu
#>        intrcp
#> x1 0.06717784
#> x2 0.06775430
#> x3 0.06508019
#> x4 0.06698698
#> 
```
