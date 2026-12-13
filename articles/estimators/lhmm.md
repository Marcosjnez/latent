# 

# Observed-data likelihood for a hidden Markov model

A trajectory is one independent unit. Within a trajectory the
observations are time ordered. Let \\\pi\\ be its initial state
distribution, \\\ell_t\\ its vector of emission log likelihoods, and
\\T_t\\ the transition matrix for the move **ending** at visit \\t\\.
Internally, rows are destinations and columns are origins, so
\\T_t(i,j)=P(Z_t=i\mid Z\_{t-1}=j)\\. `read_transitions` reshapes the
probability blocks into matrices and `transition_at` selects a shared
matrix or the matrix indexed for that move. Under transition regression
the R setup uses the predictor at the departing visit.

### param

Write \\f_t=P(Z_t\mid y\_{1:t})\\ as a column vector. The forward pass
starts with \\a_1=\pi\\. For \\t\>1\\ use \\a_t=T_t f\_{t-1}\\. With
\\b_t=\max_i\ell\_{ti}\\, the remaining operations are

\\ \begin{aligned} h_t&=\exp(\ell_t-b_t\mathbf{1}),& v_t&=h_t\odot
a_t,\\ c_t&=\mathbf{1}^\top v_t,& f_t&=\frac{v_t}{c_t}. \end{aligned} \\

Subtracting \\b_t\\ avoids overflow, and dividing by \\c_t\\ at each
visit keeps the recursion scaled.

### F

The trajectory log likelihood \\L\\ and the loss across trajectories
\\q\\, with one positive weight per trajectory, are

\\ L=\sum_t(b_t+\log c_t),\qquad F=-\sum_q w_q L_q. \\

A nonfinite emission shift or invalid forward scale yields infinite
loss. A one-visit trajectory contributes an initial distribution and an
emission, with no transition.

### smooth

Let \\B_t\\ be the scaled likelihood of the observations after \\t\\,
conditional on the state at \\t\\. Start with \\B_n=\mathbf{1}\\ at the
final visit. Moving backward, compute

\\ \begin{aligned} u_t&=(h_t\odot B_t)/c_t,\\ \gamma_t&=f_t\odot B_t,\\
B\_{t-1}&=T_t^\top u_t\qquad(t\>1). \end{aligned} \\

Here \\\gamma_t\\ is the state distribution given **all** observations
in the trajectory. The posterior joint distribution for a move is

\\ \Xi_t=T_t\odot(u_t f\_{t-1}^\top). \\

### G

For a trajectory of weight \\w\\, the gradient contributions are

\\ \begin{aligned} g\_{\pi}&=-wu_1,\\ g\_{\ell_t}&=-w\gamma_t,\\
g\_{T_t}&=-w\\u_t f\_{t-1}^\top\qquad(t\>1). \end{aligned} \\

The last contribution accumulates over all moves and trajectories
sharing that transition matrix. The probability factors in \\\Xi_t\\ are
absent from \\g\_{T_t}\\ because the derivative is taken with respect to
the transition probability itself.

### dG

Differentiate both passes once along the supplied parameter direction. A
dot denotes this change. Holding the numerical shifts fixed is valid
because they cancel between emission factors and scales. In the forward
pass, start with \\\dot a_1=\dot\pi\\ and use

\\ \begin{aligned} \dot a_t&=\dot T_t f\_{t-1}+T_t\dot
f\_{t-1}\qquad(t\>1),\\ \dot h_t&=h_t\odot\dot\ell_t,\\ \dot v_t&=\dot
h_t\odot a_t+h_t\odot\dot a_t,\\ \dot c_t&=\mathbf{1}^\top\dot v_t,\\
\dot f_t&=(\dot v_t-f_t\dot c_t)/c_t. \end{aligned} \\

In the backward pass, start with \\\dot B_n=0\\ and use

\\ \begin{aligned} \dot u_t&=(\dot h_t\odot B_t+h_t\odot\dot B_t-u_t\dot
c_t)/c_t,\\ \dot\gamma_t&=\dot f_t\odot B_t+f_t\odot\dot B_t,\\ \dot
B\_{t-1}&=\dot T_t^\top u_t+T_t^\top\dot u_t\qquad(t\>1). \end{aligned}
\\

The directional gradients require finite fitted loss.

\\ \begin{aligned} \dot g\_{\pi}&=-w\dot u_1,\\ \dot
g\_{\ell_t}&=-w\dot\gamma_t,\\ \dot g\_{T_t}&=-w(\dot u_t
f\_{t-1}^\top+u_t\dot f\_{t-1}^\top)\qquad(t\>1). \end{aligned} \\

### outcomes

The observed loss and total log likelihood use the trajectory weights.
The trajectory log likelihoods are unweighted. The matrix of filtered
state probabilities has one row per visit.

\\ \begin{aligned} \mathrm{loss}&=F,\qquad \mathrm{loglik}=-F,\\
\mathrm{loglik\\case}\_q&=L_q,\\
\mathrm{filtered}\_{qt,i}&=\Pr(Z\_{qt}=i\mid y\_{q,1:t}). \end{aligned}
\\

Source file `src/estimators/lca/lhmm.h`. [Estimator
reference](https://marcosjnez.github.io/latent/articles/estimators/estimators.md).
