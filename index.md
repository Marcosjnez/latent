# latent ![The latent ghost](reference/figures/ghost.png)

**latent** is an open-source R package for fitting models with
continuous or categorical latent variables. With **factor analysis**,
you can study how common abilities explain the correlations among test
scores. With **latent class analysis**, you can identify groups of
respondents with distinct patterns of answers to a questionnaire.

Across models, use
[`getfit()`](https://marcosjnez.github.io/latent/reference/getfit.llca.md)
to assess model fit and
[`latInspect()`](https://marcosjnez.github.io/latent/reference/latInspect.md)
to extract estimates such as factor loadings and class-specific response
probabilities.

| Function | Models |
|:---|:---|
| [`lefa()`](https://marcosjnez.github.io/latent/reference/lefa.html) | Exploratory factor analysis |
| [`lcfa()`](https://marcosjnez.github.io/latent/reference/lcfa.html) | Confirmatory factor analysis and structural equation models using `lavaan` syntax |
| [`lca()`](https://marcosjnez.github.io/latent/reference/lca.html) | Latent class, latent profile and hidden Markov models |

## Installation

You need R 4.1.0 or later. Installing **latent** from GitHub compiles
C++ code, so first check that you have the build tools for your
operating system.

- **Windows** — Install the version of
  [Rtools](https://cran.r-project.org/bin/windows/Rtools/) that matches
  your version of R.
- **macOS** — Install the Xcode Command Line Tools and [GNU Fortran for
  your version of R](https://mac.r-project.org/tools/). The
  [macrtools](https://mac.thecoatlessprofessor.com/macrtools/) package
  can help you install both.
  [OpenMP](https://mac.thecoatlessprofessor.com/macrtools/reference/openmp.html)
  is optional and allows random starts to run in parallel.
- **Linux** — Install the R development tools for your distribution. On
  Debian or Ubuntu, run `sudo apt install r-base-dev` in a terminal.

Then install **latent** from GitHub and load it in R. If you already
have `pak`, skip the first line.

``` r

install.packages("pak")
pak::pak("marcosjnez/latent")
library(latent)
```

## Examples

Both datasets come with **latent**. After loading the package, you can
run each example independently.

### Exploratory factor analysis

**Which tests measure the same ability?** The `HolzingerSwineford1939`
dataset contains scores from 301 students on nine cognitive tests. We
extract three factors and use oblimin rotation to allow the factors to
correlate.

``` r

set.seed(1)
tests <- HolzingerSwineford1939[paste0("x", 1:9)]
efa <- lefa(data = tests, nfactors = 3, rotation = "oblimin")

round(latInspect(efa, "lambda")[[1]], 2)
```

Each row of the loading matrix corresponds to a test. Tests `x4`, `x5`
and `x6` load strongly on verbal ability (0.84, 0.89 and 0.81). Test
`x9` loads on both processing speed (0.46) and visual ability (0.37).

### Confirmatory factor analysis

**How well does the model fit if each test measures only one ability?**
We fit a three-factor model to the same data using `lavaan` syntax. On
each line, the factor appears to the left of `=~` and its indicators to
the right. The three factors are free to correlate.

``` r

model <- 'visual =~ x1 + x2 + x3
          verbal =~ x4 + x5 + x6
          speed  =~ x7 + x8 + x9'

cfa <- lcfa(data = HolzingerSwineford1939, model = model)
getfit(cfa)[c("cfi", "rmsea", "srmr")]
latInspect(cfa, "residuals")[[1]]$covariance["x1", "x9"]
```

The fit indices summarize the model as a whole (CFI = 0.931, RMSEA =
0.092, SRMR = 0.065). The residual for `x1` and `x9` shows that the
model underestimates their covariance by 0.175. Recall that `x9` also
loaded on visual ability in the exploratory analysis. Here, we fixed
that loading to zero.

### Latent class analysis

**How do respondents differ in their attitudes toward surveys?** We use
four categorical indicators from the 1982 General Social Survey
(`gss82`) and compare models with one to four classes.

``` r

set.seed(17)
items <- c("PURPOSE", "ACCURACY", "UNDERSTA", "COOPERAT")
fits <- lca(data = gss82, nclasses = 1:4, multinomial = items)

plot(getfit(fits), indices = "BIC")
```

The three-class model has the lowest Bayesian information criterion
(BIC) of the four models. To interpret the classes, compare their
estimated sizes and the response probabilities for the item `PURPOSE`.

``` r

profile <- latInspect(fits[[3]], "profile")
round(profile$class_size, 2)
round(profile$indicators$PURPOSE, 2)
```

The smallest class accounts for about 17% of respondents. In this class,
the estimated probability of saying that surveys serve a good purpose is
0.15, compared with 0.89 and 0.90 in the two larger classes.

See the [package
index](https://marcosjnez.github.io/latent/reference/index.html) for
more examples and a description of each function.

## Funding

The package development is supported by two projects:

- The “DYNANSE: Righting the Wrongs. A Life Course Dynamics Approach for
  Non-Standard Employment” project, which has received funding from the
  European Research Council (ERC) under the European Union’s Horizon
  2020 research and innovation program (grant agreement No 864471).
  September 2024 – February 2026

- NWO-Open Science NL, Open Science Infrastructure. Garnier-Villarreal,
  M.(PI) & Jiménez Henríquez, MJ (Grant Agreement No 500.040.2469). Fast
  estimation of classical and new latent variable models in R. March
  2026 – February 2028. Budget: €249.873
