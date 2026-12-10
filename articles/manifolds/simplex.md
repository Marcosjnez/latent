# 

# Probabilities on the simplex

An interior probability vector $`p`$ has positive entries and
$`\mathbf 1^\mathsf T p=1`$. A tangent vector $`u`$ redistributes
probability, so $`\mathbf 1^\mathsf T u=0`$. A vector such as
$`(0.02,-0.02,0)^\mathsf T`$ transfers two percentage points between
categories.

### Gradient under the probability metric

`choose_simplex` selects the entries and `param` reads $`p`$. The metric
weights displacements by inverse probability,

``` math
\langle u,v\rangle_p=u^\mathsf T\operatorname{diag}(1/p)v .
```

Let $`g`$ be the ordinary coordinate gradient. `proj` returns the
tangent vector that represents the differential under this metric,

``` math
\operatorname{grad} f(p)
  =\left(\operatorname{diag}(p)-pp^\mathsf T\right)g .
```

### Directional curvature

For a tangent direction $`u`$ write $`\dot g=Dg(p)[u]`$. With $`\odot`$
denoting entrywise multiplication, `hess` computes

``` math
\operatorname{Hess} f(p)[u]
= p\odot\dot g+\tfrac12u\odot g
-p\left(p^\mathsf T\dot g+\tfrac12u^\mathsf T g\right)
-\tfrac12(p^\mathsf Tg)u .
```

This is the covariant derivative of the simplex gradient for the stated
metric. Its entries sum to zero, so it again describes a redistribution
of probability.

### Feasible steps and output

For the proposed $`y=p+u`$, `retr` clips entries below machine epsilon
$`\epsilon`$ and renormalizes. With $`a_i=\max(y_i,\epsilon)`$ it
returns $`a/(\mathbf1^\mathsf T a)`$.

`dconstraints` uses $`c(p)=\mathbf1^\mathsf T p-1`$, whose gradient is
$`\mathbf1`$ and whose Hessian is zero. `tangent_basis` constructs
$`m-1`$ Euclidean-orthonormal contrasts for $`m`$ categories. Column
$`j`$ has $`j`$ initial ones, followed by $`-j`$ and then zeros, all
divided by $`\sqrt{j(j+1)}`$. These contrasts span the zero-sum
subspace. `outcomes` places them at the corresponding rows of the full
coordinate vector under `tangent_basis`.

Source file `src/manifolds/simplex.h`.
