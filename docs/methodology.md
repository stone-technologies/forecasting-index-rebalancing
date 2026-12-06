# Model and reproduction notes

This repository accompanies *Forecasting Index Rebalancing with Private Inventories* (reviewed manuscript, 5 December 2026). It reproduces the paper's constructed equilibrium, forecast-error, and simulation-allocation experiments. The interactive demonstration uses the same reference model and simulated observations. It contains no market observations, broker flows, or fitted empirical coefficients.

Run the full calculation with `python reproduce.py`. The `--quick` option reduces repeated allocation and timing trials; deterministic calculations and mathematical checks are unchanged. Results are written to `results/` and figures to `figures/`. An alternative destination can be selected with `--output PATH`.

## Correspondence with the paper

| Paper section | Calculation | Python source |
| --- | --- | --- |
| Market capitalization and review probabilities | Physical crossing probability and probability-error sensitivity | `code/market_cap_prior.py` |
| Two dates with symmetric cost coefficients | Separating slopes, continuation coefficients, mean orders, and verification | `code/region_coefficients.py` |
| A retention boundary for forecast sensitivity | Admissible branches, critical retention, and cost perturbations | `code/region_figure.py`, `code/verify_region.py` |
| The cost of forecast error | Unilateral correction gains and independent original-cost checks | `code/forecast_experiments.py` |
| Finite corrections and sampling effort | Exact finite-binomial risks and constrained corrections | `code/bounded_corrections.py` |
| Forecast ranking and simulation allocation | Rank-event probabilities, pilot allocation, and production loss | `code/forecast_experiments.py` |
| Inferential feedback and a balanced cost family | Curvature decomposition, cost thresholds, and quantity scaling | `code/cost_mechanism.py` |
| Gaussian executed orders | Joint posterior and intended-order equilibrium | `code/noisy_execution.py`, `code/audit_noisy_execution.py`, `code/audit_noisy_costs.py` |

The browser implementation is `docs/model.js`. Independent Python reference values in `tests/fixtures.json` are checked by `node tests/check_browser_model.mjs`.

## Public probabilities and private positions

The public review event is a capitalization crossing at reference date $R$:

$$
D_t=\log(F_t/K_t)-b_{\rm cut},\qquad I=\mathbf 1\{D_R\geq0\}.
$$

For relative log drift $\mu_D$, relative annual volatility $\sigma_D$, and time $\tau_R$ measured in years,

$$
p_t=\Phi\!\left(\frac{D_t+\mu_D\tau_R}{\sigma_D\sqrt{\tau_R}}\right).
$$

This is a physical event probability, not an option delta. The horizon ends at the reference date. The browser converts trading sessions to years using 252 sessions per year. At zero remaining horizon it uses the crossing indicator, including equality at the threshold.

Private initial inventories $\theta_i$ have public means $m_i$. They are independent of the public review process. Strategic orders change execution pressure, but do not change the capitalization inputs or selection rule in this model. A benchmark displacement profile supplies expected holding-period increments $\alpha_r=q_rp_r$. If the review outcome is revealed before the later block, $\alpha_1=q_1I$ and $\bar\alpha_1=q_1p_0$.

## The two-date execution game

Two traders submit orders at two discretionary dates and then liquidate. The reference costs are

$$
\lambda=\eta_0=\eta_1=1,\quad L=2,\quad \phi_0=\phi_1=0,
\quad 0\leq\rho\leq1.
$$

Orders and inventories are signed quantities. A positive order is a purchase. Retention $\rho$ is the fraction of execution pressure carried between blocks. Costs and quantities use fixed normalized units; the numerical gains are not dollar profit forecasts.

The separating first order and inferred position are

$$
a_i^*=c_i+s(\theta_i-m_i),\qquad
\widehat\theta_i=m_i+\frac{a_i-c_i}{s},\qquad
\widehat x_i=\widehat\theta_i+a_i.
$$

Writing $c=\lambda(1-\rho)$, $h=\eta_1+\phi_1+L+2c$, and $d=\phi_1+L+c$, the continuation coefficients are

$$
k=-\frac{hd-c\lambda/2}{h^2-c^2},\quad
\ell=-\frac{h\lambda/2-cd}{h^2-c^2},\quad
g=-\frac{1-\rho}{h+c},\quad \beta=\frac1{h+c}.
$$

At pressure $Y=\rho\lambda(a_1+a_2)$, trader $i$ chooses

$$
u_{i,1}=k\widehat x_i+\ell\widehat x_j+gY+\beta\alpha_1
-\frac dh(\theta_i+a_i-\widehat x_i).
$$

The last term preserves the trader's actual holding after a deviation. Its rival continues to act on the holding inferred from the observed order.

After optimizing that continuation, define

$$
\begin{aligned}
r&=\ell(1+1/s)+g\rho\lambda, & f&=\lambda(1/2-\rho)r-\lambda\rho^2,\\
\tau&=\{d+c(r+\rho)\}/h, & Q_0&=\phi_0+\phi_1+L+\lambda,\\
A&=Q_0+f-\tau d, & H&=\eta_0+\lambda+Q_0+2f-h\tau^2.
\end{aligned}
$$

The slope equation is $\Psi=sH+A=0$. A candidate verifies an equilibrium only if $s\ne0$, $H\geq0$, and the mean-order system is nonsingular. Its eigenvalues are $M_+$ and $M_-$. Positive continuation curvature $h$ alone is insufficient.

For the reference costs, the steep branch is strict throughout $[0,1]$. The shallow branch is strict above

$$
\rho_c=2-\sqrt2\approx0.58578644,
\qquad s_c=\frac{163-116\sqrt2}{49}\approx-0.02140354.
$$

It is non-strict at that boundary. Below it, shallow stationary candidates have negative curvature; the zero slope at $(3-\sqrt7)/2$ is excluded. This classification concerns the stated separating family and does not select which branch would be observed.

## Forecast corrections

The comparison retains the rival's initial-order, inference, and continuation rules. The rival's later action still responds to the history created by the correcting trader. It is not a comparison between two jointly recalculated equilibria.

For deterministic forecast errors $\delta_0,\delta_1$ and conditional-mean error $\omega$, the residual and exact gain are

$$
e_0=-\delta_0+(\tau-1)\delta_1+F\omega,
\qquad
\operatorname{Reg}=\frac{e_0^2}{2H}+\frac{\delta_1^2}{2h},
\qquad \Delta a=-\frac{e_0}{H}.
$$

Here $F=\tau-1+C\beta$ and $C=\lambda(1/2-\rho)-\tau c$. For random later errors, replace $\delta_1$ in $e_0$ by its conditional mean and $\delta_1^2$ in the last term by its conditional second moment. Error components are combined before squaring.

With a limit $|\Delta a|\leq B$ on the initial correction, replace the first term by

$$
G_B(e,H)=
\begin{cases}
e^2/(2H), & H>0,\ |e|\leq HB,\\
B|e|-HB^2/2, & H>0,\ |e|>HB,\\
B|e|, & H=0.
\end{cases}
$$

The maximizing correction is clipped to $[-B,B]$. The later order is still optimized. The cap is a restriction on this unilateral correction, not an equilibrium in which every trader has new order constraints.

Along the shallow branch, $H$ approaches zero linearly as $\rho$ approaches $\rho_c$ from above. The unrestricted current-error gain diverges for fixed nonzero error; the bounded gain tends to $B|\delta_0|$. The simultaneous mean-order response of both traders, $1/M_+$, remains finite at the boundary.

## Simulation effort

For $n$ independent Bernoulli draws and $\delta=q(p-\widehat p_n)$, expected bounded gain has rate $n^{-1}$ at each fixed $H>0$. Its supremum over positive curvatures approaching zero has rate $n^{-1/2}$. These statements concern simulation error under a maintained event law, not misspecification of that law.

For mixed current/later state loadings $(a_j,b_j)$, the fixed-assessment weight is

$$
w_j=\pi_jp_j(1-p_j)\left[
\frac{\{a_j+(1-\tau)b_j\}^2}{2H}+\frac{b_j^2}{2h}
\right].
$$

Known weights give continuous allocations $n_j\propto\sqrt{w_j}$. The integer implementation minimizes $\sum_jw_j/n_j$ with a minimum count in every state. The uniform near-critical bound instead gives allocations proportional to $\mathfrak a_j^{2/3}$, where $\mathfrak a_j=\pi_jB_j|q_j|\sqrt{p_j(1-p_j)}$.

The rank experiment has 24 independently eligible rivals. Inclusion occurs when at most nine eligible rivals exceed the candidate. Six candidate gaps are repeated for current-only and later-only loadings. Reference probabilities use conditional Poisson-binomial recursion and 256-node Gauss–Hermite integration. The browser stores those reference probabilities and simulates independent Bernoulli rank indicators, which have exactly the same success-count distribution as full independent rank draws.

The feasible allocation uses 32 pilot draws per state by default, estimates probabilities with $(S+1/2)/(n_{\rm pilot}+1)$, and charges every pilot draw to the total budget. Pilot observations are excluded from production. The browser simulates a pilot and evaluates its conditional expected production loss using the reference probabilities. Cost-weighted allocation can lose to uniform sampling when its overhead exceeds its production benefit. A single seeded pilot is illustrative; the Python reproduction reports repeated-trial averages.

## Executed-order noise

With Gaussian private inventories and shocks, the intended order $b_i$ is followed by execution $a_i=b_i+Z_i$. Executed orders are public; intentions and shocks are not separately public. The posterior coefficient and remaining variance fraction are

$$
\varepsilon=\sigma_z^2/\sigma_\theta^2,
\qquad K=\frac{s}{s^2+\varepsilon},
\qquad v_{\rm post}=\frac{\varepsilon}{s^2+\varepsilon}.
$$

The rival-response coefficient becomes $r=\ell(1+K)+g\rho\lambda$. The intended slope and posterior must be solved jointly through $sH+A=0$. Actual holdings remain private continuation inputs.

The demonstrated critical branch is

$$
s_c(\varepsilon)=\frac{s_c-\sqrt{s_c^2-4\varepsilon}}2,
\qquad \varepsilon_*=s_c^2/4.
$$

The paper verifies a local branch for sufficiently small noise. Its numerical illustration uses $\varepsilon/\varepsilon_*\in\{0,0.02,0.10\}$ and $10^{-7}\leq\rho-\rho_c\leq0.02$. Each displayed numerical equilibrium must also satisfy the slope, curvature, and mean-system checks. The other algebraic root and the merging endpoint are not classified by this local result. At the illustrated critical ratio $0.10$, 2.5658% of prior inventory variance remains.

In this extension the correction limit applies to the intended order. Executed Gaussian orders are unbounded. The demonstrated forecast correction changes the current coefficient only, keeping the later forecast and its conditional mean exact.

## Scope and numerical accuracy

The browser uses double-precision arithmetic. The reproduction includes independent original-cost and symbolic checks, and uses higher precision for near-critical calculations. A small residual is a numerical verification at the displayed parameter point, not a proof of an unexamined global branch.

The paper's historical basket results are outside this simulation package. A demonstration on synthetic returns can illustrate sequential prediction and evaluation, but cannot reproduce historical performance. In particular, accumulating one-session forecasts that update after each observation is different from forecasting an entire cumulative path at a fixed origin.
