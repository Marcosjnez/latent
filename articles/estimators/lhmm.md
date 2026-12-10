# 

# Observed-data likelihood for a hidden Markov model

`src/estimators/lca/lhmm.h`

A trajectory is one independent unit. Within a trajectory the
observations are time ordered. Let $`\pi`$ be its initial state
distribution, $`\ell_t`$ its vector of emission log likelihoods, and
$`T_t`$ the transition matrix for the move **ending** at visit $`t`$.
Internally, rows are destinations and columns are origins, so
$`T_t(i,j)=P(Z_t=i\mid Z_{t-1}=j)`$. `read_transitions` reshapes the
probability blocks into matrices and `transition_at` selects a shared
matrix or the matrix indexed for that move. Under transition regression
the R setup uses the predictor at the departing visit.

### Forward pass and loss

Write $`f_t=P(Z_t\mid y_{1:t})`$ as a column vector. `param` starts the
prediction at $`a_1=\pi`$. For $`t>1`$ use $`a_t=T_t f_{t-1}`$. With
$`b_t=\max_i\ell_{ti}`$, the remaining operations are

``` math
h_t=\exp(\ell_t-b_t\mathbf1),\quad v_t=h_t\odot a_t,\quad
c_t=\mathbf1^\top v_t,\quad f_t=v_t/c_t .
```

Subtracting $`b_t`$ avoids overflow, and dividing by $`c_t`$ at each
visit keeps the recursion scaled. The trajectory log likelihood is
$`L=\sum_t(b_t+\log c_t)`$. Across trajectories $`q`$, `F` adds
$`F=-\sum_q w_q L_q`$ using one positive weight per trajectory. A
nonfinite emission shift or invalid forward scale yields infinite loss.

### Backward pass and gradient

Let $`B_t`$ be the scaled likelihood of the observations after $`t`$,
conditional on the state at $`t`$. `smooth` starts with $`B_n=\mathbf1`$
at the final visit. Moving backward, compute

``` math
u_t=h_t\odot B_t/c_t,\qquad
\gamma_t=f_t\odot B_t,\qquad
B_{t-1}=T_t^\top u_t\quad(t>1).
```

$`\gamma_t`$ is the state distribution given **all** observations in the
trajectory. The posterior joint distribution for a move is
$`\Xi_t=T_t\odot(u_t f_{t-1}^\top)`$. For a trajectory of weight $`w`$,
`G` adds

``` math
g_{\pi}=-wu_1,\qquad
g_{\ell_t}=-w\gamma_t,\qquad
g_{T_t}=-w\,u_t f_{t-1}^\top \quad(t>1).
```

The last contribution accumulates over all moves and trajectories
sharing that transition matrix. The probability factors in $`\Xi_t`$ are
absent from $`g_{T_t}`$ because the derivative is taken with respect to
the transition probability itself.

### Hessian action

`dG` differentiates both passes once along the supplied parameter
direction. A dot denotes this change. Holding the numerical shifts fixed
is valid because they cancel between emission factors and scales. In the
forward pass, $`\dot a_1=\dot\pi`$ and
$`\dot a_t=\dot T_t f_{t-1}+T_t\dot f_{t-1}`$. Then

``` math
\dot h_t=h_t\odot\dot\ell_t,\quad
\dot v_t=\dot h_t\odot a_t+h_t\odot\dot a_t,\quad
\dot c_t=\mathbf1^\top\dot v_t,\quad
\dot f_t=(\dot v_t-f_t\dot c_t)/c_t .
```

In the backward pass, start with $`\dot B_n=0`$ and use

``` math
\begin{aligned}
\dot u_t&=(\dot h_t\odot B_t+h_t\odot\dot B_t-u_t\dot c_t)/c_t,\\
\dot\gamma_t&=\dot f_t\odot B_t+f_t\odot\dot B_t,\\
\dot B_{t-1}&=\dot T_t^\top u_t+T_t^\top\dot u_t .
\end{aligned}
```

The contributions are $`-w\dot u_1`$, $`-w\dot\gamma_t`$, and
$`-w(\dot u_t f_{t-1}^\top+u_t\dot f_{t-1}^\top)`$ for the initial
probabilities, emission logs, and transitions. Derivatives require
finite fitted loss.

`outcomes` returns the loss, its negative as the total log likelihood,
unweighted trajectory log likelihoods, and a matrix of filtered
probabilities with visits in rows. A one-visit trajectory contributes an
initial distribution and an emission, with no transition.
