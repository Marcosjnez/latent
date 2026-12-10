# 

# Conditional Gaussian discrepancy with observed predictors

`src/estimators/cfa/cfa_fml_x.h`

### Conditional means and residual moments

The model has conditional mean $`a+Bx`$ and residual covariance $`M`$
for the $`p`$ outcomes. $`B`$ is the **implied outcome slope matrix**
produced upstream. The sample supplies outcome mean $`m`$, covariance
$`S`$, predictor mean $`\bar x`$, predictor covariance $`C`$, and
cross-covariance $`Y=S_{yx}`$. The predictor quantities and $`Y`$ are
fixed within this header. `param` assembles

``` math
\begin{aligned}
\delta&=m-a-B\bar x,& D&=Y-BC,\\
U&=S-BY^\top-YB^\top+BCB^\top,& T&=U+\delta\delta^\top .
\end{aligned}
```

$`U`$ is the sample covariance of the residuals obtained using the model
slopes. $`T`$ also accounts for the mean residual. Put $`K=M^{-1}`$ and
$`S_*=S-YC^+Y^\top`$, where $`C^+`$ is the Moore–Penrose inverse. The
explained part $`YC^+Y^\top`$ is cached in the setup. The saturated
reference is available if $`S_*`$ is positive definite and
$`n>p+\operatorname{rank}(C)`$.

### Objective and gradient

With weight $`w`$, `F` adds

``` math
F=w\{\log|M|+\operatorname{tr}(KT)-b\},
\qquad
b=\begin{cases}\log|S_*|+p&\text{if the reference is available},\\0&\text{otherwise}.\end{cases}
```

An invalid model covariance gives infinite loss and this header skips
the derivative contribution. Let $`A=S_*^{-1}`$ when the reference is
available and $`A=0`$ otherwise. `G` calculates

``` math
\begin{aligned}
g_M&=w(K-KTK),&g_S&=w(K-A),\\
g_m&=2wK\delta,&g_a&=-g_m,\\
g_B&=-2wKD-g_m\bar x^\top .
\end{aligned}
```

The first term in $`g_B`$ uses predictor–residual covariance. Even when
that term vanishes, slopes can affect the fitted mean if $`\bar x`$ is
nonzero.

### Directional gradient and output

For `dG` take $`\dot K=-K\dot M K`$, $`\dot D=-\dot B C`$,
$`\dot\delta=\dot m-\dot a-\dot B\bar x`$ and

``` math
\dot T=\dot S-\dot B D^\top-D\dot B^\top+
        \dot\delta\delta^\top+\delta\dot\delta^\top .
```

Then the Hessian action is

``` math
\begin{aligned}
\dot g_M&=w(\dot K-\dot KTK-K\dot TK-KT\dot K),&
\dot g_S&=w(\dot K+A\dot S A),\\
\dot g_m&=2w(\dot K\delta+K\dot\delta),&
\dot g_a&=-\dot g_m,\\
\dot g_B&=-2w(\dot K D+K\dot D)-\dot g_m\bar x^\top .
\end{aligned}
```

`outcomes` reports $`U-M`$, $`\delta`$, and the Gaussian log likelihood
$`-n\{p\log(2\pi)+\log|M|+\operatorname{tr}(KT)\}/2`$. It also reports
saturated and independence references when defined. The independence
reference keeps unrestricted predictor slopes and uses the diagonal of
$`S_*`$ as its residual covariance. It needs positive diagonal elements
and $`n>\operatorname{rank}(C)+1`$.
