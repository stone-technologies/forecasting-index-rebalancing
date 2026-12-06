# Model and reproduction notes

This repository accompanies *Forecasting Index Rebalancing with Private Inventories* by Khizar Qureshi and Jose Blanchet. The default browser example simulates an index review, estimates parameters from a separate training sample, and calculates two traders' orders and costs. Other panels reproduce the paper's normalized equilibrium, forecast-error, and allocation experiments. Every price, volume, inventory, execution observation, and forecast score is synthetic.

[Open the interactive demo](https://stone-technologies.github.io/forecasting-index-rebalancing/).

Run the full calculation with `python reproduce.py`. The `--quick` option reduces repeated allocation and timing trials; deterministic calculations and mathematical checks are unchanged. Results are written to `results/` and figures to `figures/`. An alternative destination can be selected with `--output PATH`.

## Synthetic index review

The default example has 24 companies, ten index members, $5 billion of tracking AUM, and 126 training sessions ending at day 0. The reference, announcement, and implementation dates are $R=20$, $A=25$, and $E=35$. The displayed window ends at day 45. These are trading-session offsets.

### Market and review rule

For company $j$, daily log returns follow

$$
\log(P_{j,t+1}/P_{j,t})=\frac{\mu_{\log}}{252}
+\frac{\sigma_j}{\sqrt{252}}\left(\sqrt{\varrho}\,Z_t+\sqrt{1-\varrho}\,Z_{j,t}\right),
$$

with independent standard normal shocks. The default annual log drift is 4%, the common return correlation $\varrho$ is 0.55, and the root mean square of the company volatilities is 35%. Relative company-volatility multipliers are fixed and normalized to have mean square one. Log drift is the mean log return; no additional Itô adjustment is subtracted from this input. The return correlation $\varrho$ is distinct from execution retention $\rho$.

Share counts and float factors remain fixed. Positive synthetic daily volumes determine trailing 20-session ADV. Current membership comes from a previous review 63 sessions before day 0 by default. Each company satisfies the model's eligibility assumptions; selection is the top $K$ full-capitalization companies at $R$.

Every Monte Carlo draw simulates and ranks the entire universe, selecting exactly $K$ members. Thus

$$
\sum_j\widehat p_j=K
$$

holds exactly up to floating-point summation. The initial table uses 2,000 joint draws by default. Before $R$, conditional probabilities update from each observed simulated capitalization using up to 512 draws per date. At $R$, public reference inputs reveal the deterministic ranking, so probabilities become zero or one. The official announcement occurs at $A$; it adds no uncertainty resolution under this fully observed selection rule.

The forecast-weight column averages reference-date float-capitalization weights across the joint simulations. It is distinct from a forecast of effective-date dollar flows. A common log-drift change multiplies every future capitalization by the same deterministic factor and therefore does not change relative ranks or normalized weights in this model.

### Effective-date fund orders

Let $J_j^{\rm old}$ be the old membership and $J_j^{\rm new}$ the membership selected at $R$. At $E$, both portfolios are marked using the same exogenous prices:

$$
w_{j,E}^{b}=\frac{J_j^b F_{j,E}f_j}{\sum_k J_k^bF_{k,E}f_k},
\qquad b\in\{\mathrm{old},\mathrm{new}\},
$$

where $f_j$ is the fixed float factor. With stated AUM $V$,

$$
\mathrm{Flow}_{j,E}=V(w_{j,E}^{\rm new}-w_{j,E}^{\rm old}),\qquad
\mathrm{Shares}_{j,E}=\frac{\mathrm{Flow}_{j,E}}{P_{j,E}}.
$$

The same AUM marks both portfolios. Each weight vector sums to one, net flow is zero, and aggregate buys equal aggregate sells. The table reports additions, deletions, and continuing-member reweights. Effective-date outcomes never enter the initial probability calculation.

### Benchmark component and trader units

For a current nonmember, the selected event is addition; for a current member, it is deletion. A potential flow $F^{\rm pot}$ is constructed from day-0 capitalization and current membership. It supplies the illustrative amplitude

$$
d=\operatorname{sgn}(F^{\rm pot})\,a\,P_0
\sqrt{\frac{|F^{\rm pot}|}{P_0\mathrm{ADV}_{\rm shares}}},
\qquad a=0.03\ \text{by default}.
$$

This square-root rule is a declared scenario assumption, not an empirical fit. Its input is potential pre-review flow, not the realized order at $E$. The benchmark component is $d\zeta_t p_t$, where the piecewise linear profile satisfies $\zeta_0=0$, $\zeta_R=0.35$, $\zeta_E=1$, and $\zeta_{\rm end}=0.25$. The exogenous price and the price plus this component are plotted separately. Neither benchmark displacement nor strategic pressure changes the capitalization used for selection. Index-fund demand is represented once through the benchmark component rather than also entering as a third strategic order.

One game quantity unit is $Q_*=\mathrm{ADV}_{\rm shares}$ and one price unit is $P_*=0.01P_0$. A normalized cost is converted to dollars by multiplying by $Q_*P_*$. The two trading decisions occur at day 0 and $R$, followed by compulsory liquidation at $E$. The profile gives normalized benchmark coefficients $q_0=0.35d/P_*$ and $q_1=0.65d/P_*$. The first decision uses $q_0p_0$ and the later conditional mean $q_1p_0$; the second decision uses the observed outcome $q_1I$.

Initial inventories are independent Gaussian draws with public means $(0.3,-0.2)$ in ADV units and a user-specified common standard deviation. They are independent of public market shocks. The general-cost solver computes the separating slope and verifies $s\ne0$, $H\geq0$, and a nonsingular mean-order system. Inventory penalties $\phi_0=\phi_1=0$ are maintained. The numerical boundary $2-\sqrt2$ belongs to the separate reference-cost experiment; it is not assumed after changing cost ratios.

Orders are chosen under the entered planning coefficients. Pressure and realized cost use the generating execution coefficients. When fitted and generating inputs differ, this is an evaluation of a strategy computed from estimates, not an equilibrium claim under the generating law. Writing $a_i,u_i$ for the two orders, $x_{i,0}=\theta_i+a_i$, $x_{i,1}=x_{i,0}+u_i$, $Q^{(0)}=\sum_i a_i$, and $Q^{(1)}=\sum_i u_i$, generating pressure is

$$
Y_1=\rho\lambda Q^{(0)},\qquad Y_2=\rho(Y_1+\lambda Q^{(1)}).
$$

The reported realized normalized model cost is

$$
\begin{aligned}
C_i={}&\frac{\eta_0a_i^2}{2}+\frac{\lambda a_iQ^{(0)}}{2}-q_0I x_{i,0}\\
&+\frac{\eta_1u_i^2}{2}+u_iY_1+\frac{\lambda u_iQ^{(1)}}{2}-q_1I x_{i,1}\\
&-x_{i,1}Y_2+\frac{\lambda x_{i,1}}2\sum_jx_{j,1}+\frac{Lx_{i,1}^2}{2}.
\end{aligned}
$$

Compulsory liquidation leaves both inventories at zero. The table separates execution/liquidation cost, benchmark credit, and their difference. It does not add gains or losses from the unrelated exogenous stock-price path.

## Parameter estimation

Training ends at day 0. Price-history shocks, future market shocks, initial inventory draws, Monte Carlo draws, and execution-calibration shocks use separate seeded streams. Applying estimates changes planning inputs without regenerating history, future prices, membership outcomes, or private inventory draws. Generating values are displayed for comparison and do not enter the estimation formulas.

The market fit estimates stock variances, average pairwise correlation, and annual mean log return. Aggregate volatility is the square root of average annualized stock variance. Drift uncertainty uses the time series of cross-sectional mean returns, preserving correlation across stocks. Volatility and correlation intervals use date-level delta-method scores. The displayed intervals are approximate 95% normal intervals under independent training dates; they do not measure misspecification uncertainty.

**Use estimates** also applies the estimated company-volatility profile. If the aggregate model volatility is then edited, the estimated profile is rescaled to that root mean square volatility. Turning off **Use estimated company volatilities** uses the fixed relative profile of the declared scenario instead. **Use generating values** restores the generating parameters and that fixed profile.

Execution parameters use a separate sample of observed synthetic pressure, signed quantities, and average execution prices. The default has 600 observations, with independent pressure noise standard deviation 0.06 and execution-price noise standard deviation 0.04 in normalized price units. These noise settings belong to the data-generating experiment; regression standard errors use fitted residual variance.

The pressure observation equation is

$$
y_{\rm next}=\rho y_{\rm prev}+\rho\lambda Q+\epsilon.
$$

An intercept is included in the fitted regression. If the estimated coefficients on prior pressure and net quantity are $\widehat a$ and $\widehat b$, then $\widehat\rho=\widehat a$ and $\widehat\lambda=\widehat b/\widehat a$. The ratio's standard error includes their covariance. If retention is too close to zero to distinguish reliably from zero, the impact ratio is reported as unidentified.

For block $r\in\{0,1\}$, the average execution-price observation is

$$
\mathrm{Slippage}_r=y_{\rm prev}+\frac\lambda2 Q+\frac{\eta_r}{2}q+\nu.
$$

The block-specific regression includes an intercept, prior pressure, aggregate signed quantity $Q$, and own quantity $q$. Twice the own-quantity coefficient estimates $\eta_r$, and its standard error is doubled as well. This convention follows the average price obtained by dividing the block's quadratic execution cost by its signed order.

The seven fitted parameters are annual volatility, common correlation, annual log drift, $\rho$, $\lambda$, $\eta_0$, and $\eta_1$. The user can enter admissible model values directly. Invalid estimates are retained for inspection rather than silently clipped. Liquidation cost $L$, inventory dispersion, and the benchmark-amplitude rule remain assumptions. Daily prices alone do not identify private inventories or execution costs; the cost fit depends on the additional execution observations explicitly supplied by the synthetic experiment.

## Correspondence with the paper

| Paper section | Calculation | Source |
| --- | --- | --- |
| Market capitalization and review probabilities | Physical crossing probability and probability-error sensitivity | `code/market_cap_prior.py` |
| Two dates with symmetric cost coefficients | Separating slopes, continuation coefficients, mean orders, and verification | `code/region_coefficients.py` |
| A retention boundary for forecast sensitivity | Admissible branches, critical retention, and cost perturbations | `code/region_figure.py`, `code/verify_region.py` |
| The cost of forecast error | Unilateral correction gains and independent original-cost checks | `code/forecast_experiments.py` |
| Finite corrections and sampling effort | Exact finite-binomial risks and constrained corrections | `code/bounded_corrections.py` |
| Forecast ranking and simulation allocation | Rank-event probabilities, pilot allocation, and production loss | `code/forecast_experiments.py` |
| Inferential feedback and a balanced cost family | Curvature decomposition, cost thresholds, and quantity scaling | `code/cost_mechanism.py` |
| Gaussian executed orders | Joint posterior and intended-order equilibrium | `code/noisy_execution.py`, `code/audit_noisy_execution.py`, `code/audit_noisy_costs.py` |
| Propositions 4.3 and 5.5 | Probability-to-order response and capitalization-gap loss | `docs/model.js`, `code/verify_market_cap_equilibrium.py` |
| Equation (5.15) | Allocation for the uniform near-critical bound | `docs/model.js` |
| Section 7 and the filter discussion in SM10.5 | Synthetic martingale illustration of tracking versus prediction | `docs/model.js` |
| Sections 3 and 4, with declared synthetic-market assumptions | Complete review, joint rank probabilities, flows, and general-cost trading strategy | `docs/rebalance-model.js` |
| Additional synthetic-data exercise | Market and execution parameter estimation | `docs/calibration.js` |

The normalized reference implementation is `docs/model.js`. Independent Python values in `tests/fixtures.json` are checked by `node tests/check_browser_model.mjs`. Additional checks are in `tests/check_paper_experiments.mjs`, `tests/check_rebalance_model.mjs`, and `tests/check_calibration.mjs`. The parameter-estimation exercise is a synthetic implementation example; it is not an empirical identification result from the paper. The tracking exercise illustrates the evaluation mechanism without reproducing the historical dataset or calibrated return model.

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

### From a probability to an order

At a fixed verified equilibrium, a common probability revision changes the two mean orders by the same amount:

$$
c_i(p')-c_i(p)=\frac{q_0-F_sq_1}{M_+}(p'-p),\qquad i=1,2.
$$

This is Proposition 4.3. The probability leaves the inventory slope, curvature, and inference coefficients unchanged. The displayed order levels solve the two-by-two mean-order system with public inventory means $(m_1,m_2)=(0.3,-0.2)$. These are constructed signed quantities. Both mean orders respond regularly as the shallow branch approaches zero unilateral curvature because $M_+$ remains nonzero.

The capitalization-error experiment compares the maintained $p=p(D)$ with the stored approximation $\widehat p=p(D+e)$. The same probability error enters both the current coefficient and the later conditional mean; the later outcome itself is observed exactly:

$$
\delta_0=q_0(p-\widehat p),\qquad
\delta_1=0,\qquad
\omega=q_1(p-\widehat p).
$$

Consequently,

$$
\chi_s=F_sq_1-q_0,\qquad
e_0=\chi_s(p-\widehat p),\qquad
\operatorname{Reg}=\frac{\chi_s^2}{2H_s}(p-\widehat p)^2\quad(H_s>0).
$$

With an initial correction cap, the gain is $G_B(e_0,H_s)$. When $\chi_s=0$, the two error channels cancel and this loss vanishes. Small curvature alone is insufficient to establish a large loss. The common change in both mean orders is $-\chi_s(p-\widehat p)/M_+$; the unilateral corrective order instead optimizes against a rival retaining its original prescription and inference rule.

For $|e|\leq\epsilon$, $\sigma_D>0$, and $\tau_R>0$, Proposition 5.5 gives the exact worst probability discrepancy

$$
m_\epsilon=2\Phi\!\left(\frac{\epsilon}{2\sigma_D\sqrt{\tau_R}}\right)-1.
$$

The corresponding sharp bounds are $\chi_s^2m_\epsilon^2/(2H_s)$ without a cap and $G_B(\chi_sm_\epsilon,H_s)$ with a cap. The zero-horizon and zero-volatility browser cases instead use the deterministic crossing indicator; these positive-variance formulas do not apply there.

## The two-date execution game

Two traders submit orders at two discretionary dates and then liquidate. The separate reference-experiment costs are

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

At the verified boundary, the browser evaluates the bounded expression directly. If $H=0$ and $e\ne0$, the unrestricted initial correction problem has no finite maximizer; its value is not displayed as an ordinary finite number. If $e=0$, the initial gain is zero and every permitted initial correction has the same profiled cost. The later gain remains $\delta_1^2/(2h)$.

Along the shallow branch, $H$ approaches zero linearly as $\rho$ approaches $\rho_c$ from above. The unrestricted current-error gain diverges for fixed nonzero error; the bounded gain tends to $B|\delta_0|$. The simultaneous mean-order response of both traders, $1/M_+$, remains finite at the boundary.

## Simulation effort

For $n$ independent Bernoulli draws and $\delta=q(p-\widehat p_n)$, expected bounded gain has rate $n^{-1}$ at each fixed $H>0$. Its supremum over positive curvatures approaching zero has rate $n^{-1/2}$. These statements concern simulation error under a maintained event law, not misspecification of that law.

For mixed current/later state loadings $(a_j,b_j)$, the fixed-assessment weight is

$$
w_j=\pi_jp_j(1-p_j)\left[
\frac{\{a_j+(1-\tau)b_j\}^2}{2H}+\frac{b_j^2}{2h}
\right].
$$

Known weights give continuous allocations $n_j\propto\sqrt{w_j}$. The integer implementation minimizes $\sum_jw_j/n_j$ with a minimum count in every state.

The rank experiment has 24 independently eligible rivals. Inclusion occurs when at most nine eligible rivals exceed the candidate. Six candidate gaps are repeated for current-only and later-only loadings. Reference probabilities use conditional Poisson-binomial recursion and 256-node Gauss–Hermite integration. The browser stores those reference probabilities and simulates independent Bernoulli rank indicators, which have exactly the same success-count distribution as full independent rank draws.

The feasible allocation uses 32 pilot draws per state by default, estimates probabilities with $(S+1/2)/(n_{\rm pilot}+1)$, and charges every pilot draw to the total budget. Pilot observations are excluded from production. The browser simulates a pilot and evaluates its conditional expected production loss using the reference probabilities. Cost-weighted allocation can lose to uniform sampling when its overhead exceeds its production benefit. A single seeded pilot is illustrative; the Python reproduction reports repeated-trial averages.

### The uniform near-critical objective

For current-only errors and finite corrections, define

$$
\mathfrak a_j=\pi_jB_j|q_j|\sqrt{p_j(1-p_j)}.
$$

The uniform expected-gain bound is $\sum_j\mathfrak a_j/\sqrt{n_j}$. With known probabilities and continuous total budget $M$, Equation (5.15) gives

$$
n_j^*=M\frac{\mathfrak a_j^{2/3}}{\sum_k\mathfrak a_k^{2/3}},\qquad
\min\sum_j\frac{\mathfrak a_j}{\sqrt{n_j}}
=\frac{(\sum_j\mathfrak a_j^{2/3})^{3/2}}{\sqrt M}.
$$

The browser uses six current-only rank states, equal masses $\pi_j=1/6$, a common correction limit $B_j=B$, and constructed loadings $q_j=(0.25,0.5,1,1,2,3)$. Their probabilities are the same six reference probabilities used in the twelve-state experiment. The integer optimum allocates each remaining draw by its marginal bound reduction,

$$
\mathfrak a_j\left(\frac1{\sqrt{n_j}}-\frac1{\sqrt{n_j+1}}\right),
$$

starting with one draw per state. The comparison uses known probabilities and no pilot. It optimizes the Jensen bound and the common-factor leading asymptotic loss; it is not asserted to minimize exact finite-binomial risk. The square-root allocation in the twelve-state experiment and this $2/3$-power allocation optimize different objectives and should be compared within their respective experiments. At $B=0$, every gain bound is zero and the allocation is immaterial.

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

## Tracking versus prediction on synthetic returns

The separate return experiment concerns the forecast-evaluation issue in Section 7. It uses independent synthetic cycles with normalized returns

$$
r_t\overset{\mathrm{iid}}{\sim}N(0,1).
$$

The known daily standard deviation is one, so every loss uses the same fixed variance normalization. There is no historical calibration, signal selection, or fit to evaluation returns. Under this maintained law the correct conditional mean is zero.

One return $r_0$ is observed at the forecast origin. For filter gain $\kappa\in(0,1]$ and output multiplier $g$, initialize $m_0=\kappa r_0$. For future sessions $t=1,\ldots,T$, the sequential forecast and update are

$$
f_t=g m_{t-1},\qquad
m_t=(1-\kappa)m_{t-1}+\kappa r_t.
$$

The prediction is recorded before $r_t$ is observed. Only then does the filter update. Its exact finite-window identity is

$$
\sum_{s=1}^t f_s
=g\left[\sum_{s=1}^t r_s-\frac{m_t-m_0}{\kappa}\right].
$$

When $g$ is near one, the sequential cumulative forecast can resemble the realized cumulative path because their difference depends on the endpoint filter states. This identity does not make the next return predictable.

The fixed-origin comparator freezes the origin state and projects $f_{t\mid0}=g m_0$ at every future date. Its cumulative projection is $tgm_0$ and never uses a future return. This is an explicit frozen-state extrapolation; the zero forecast remains the true conditional-mean forecast under the null. The browser reports three distinct scores against zero:

- **Daily RMSE:** the square root of mean squared one-session errors across cycles and dates.
- **Sequential path RMSE:** the square root of mean squared errors between realized cumulative returns and accumulated updating forecasts across cycles and dates.
- **Fixed-origin endpoint RMSE:** the square root of mean squared errors in the final cumulative return, using only the origin information.

Endpoint correlation between sequential cumulative forecasts and realized endpoints is computed across independent simulated cycles, not from the dates of a single path. It is a tracking diagnostic. The first seeded cycle supplies the illustrative path; the aggregate scores use every simulated cycle.

The finite-horizon expected daily MSE of the sequential forecast is available analytically:

$$
\mathbb E\left[\frac1T\sum_{t=1}^T(r_t-f_t)^2\right]
=1+\frac{g^2}{T}\sum_{t=1}^T
\frac{\kappa}{2-\kappa}\left[1-(1-\kappa)^{2t}\right].
$$

It exceeds the zero forecast's value of one when $g\ne0$. The frozen-state daily MSE is $1+g^2\kappa^2$, and its expected endpoint MSE is $T+T^2g^2\kappa^2$. Finite samples may vary around these expectations. Changing the seed draws a new sample; it does not change the theoretical null. The multiplier is a user-selected parameter and is never estimated from the displayed evaluation sample.

## Scope and numerical accuracy

The browser uses double-precision arithmetic. The reproduction includes independent original-cost and symbolic checks, and uses higher precision for near-critical calculations. A small residual is a numerical verification at the displayed parameter point, not a proof of an unexamined global branch.

The paper's historical basket results are outside this simulation package. The synthetic return experiment demonstrates sequential prediction and evaluation, but cannot reproduce historical performance. In particular, accumulating one-session forecasts that update after each observation is different from forecasting an entire cumulative path at a fixed origin.
