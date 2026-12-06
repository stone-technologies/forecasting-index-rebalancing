# Forecasting Index Rebalancing with Private Inventories

Interactive simulation and numerical reproduction for the paper by Khizar Qureshi and Jose Blanchet.

**[Open the interactive demo](https://stone-technologies.github.io/forecasting-index-rebalancing/)** · **[Model and methodology](docs/methodology.md)**

The default demo simulates a complete index review: stock prices and volumes, current membership, inclusion probabilities, revised constituents and weights, fund orders, and two traders' orders and costs. Parameters can be estimated from the synthetic training sample or entered directly. All calculations run in the browser; no API key or data connection is required.

Every observation is simulated. The historical MSCI and cross-index studies require their underlying data and are outside this package.

## Index review simulation

The initial settings are:

| Input | Default |
| --- | ---: |
| Companies / index members | 24 / 10 |
| Synthetic tracking AUM | $5 billion |
| Training history through day 0 | 126 sessions |
| Reference date $R$ | Day 20 |
| Announcement date $A$ | Day 25 |
| Implementation date $E$ | Day 35 |
| Displayed end | Day 45 |
| Joint simulation draws at day 0 | 2,000 |
| Root mean square annual stock volatility / common correlation | 35% / 0.55 |
| Annual mean log return | 4% |

Current membership comes from a previous synthetic review. At $R$, the ten companies with the largest full market capitalizations become the target members. Weights use float-adjusted capitalization. The simulator ranks the complete universe in every draw, so inclusion probabilities sum to ten. Probabilities update from the observed synthetic price path and become zero or one at $R$, when the public ranking reveals the outcome. $A$ is the official announcement date.

Fund orders at $E$ use the realized selection and effective-date prices. The constituent table includes additions, deletions, continuing-member reweights, dollar flows, shares, and flow as a percentage of trailing ADV. Old and target weights each sum to one; aggregate purchases and sales balance at the stated AUM.

Select a company to inspect its probability, price path, benchmark component, and trading calculation. Two traders act at day 0 and $R$, then liquidate at $E$. Their private initial inventories are generated independently of the market. One quantity unit is the company's trailing 20-session ADV in shares; one price unit is 1% of its day-0 price.

The benchmark amplitude is an explicit scenario assumption:

$$
d=\operatorname{sign}(\text{potential flow})\,
\text{impact amplitude}\times P_0
\sqrt{\frac{|\text{potential flow}|}{P_0\,\mathrm{ADV}_{\rm shares}}}.
$$

The potential flow is constructed from day-0 information. The default impact amplitude is 3% at one ADV; it is not an empirical estimate. The benchmark profile is zero at day 0, 0.35 at $R$, one at $E$, and 0.25 at the end of the displayed window. This component and strategic execution pressure are kept separate from the exogenous capitalization price. Fund flow is not inserted a second time as an outside strategic order.

The reported realized model cost includes execution, compulsory liquidation, and the benchmark-return credit. Dollar values convert these normalized costs using the displayed price and quantity units. They are not total profit and loss on the simulated stock-price path.

## Parameter estimates

Open **[Parameter estimates](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=calibration)** and click **Estimate parameters**. The table shows the generating value, estimate, approximate 95% interval, and editable model value. **Use estimates** applies the fitted values; **Use generating values** restores the known synthetic parameters. Changing model values leaves the training sample, future stock prices, realized review selection, and private inventory draws fixed. Changing the training length or a generating parameter creates a different sample.

| Parameter | Observations and estimator |
| --- | --- |
| Annual volatility | Root mean square of annualized stock volatility estimates from training log returns |
| Common correlation | Average pairwise sample correlation |
| Annual log drift | Annualized cross-sectional mean return; its uncertainty accounts for correlation across stocks |
| Retention $\rho$ | Regression of next-block pressure on prior pressure and aggregate signed quantity |
| Impact $\lambda$ | Retained-flow coefficient divided by estimated retention |
| Temporary costs $\eta_0,\eta_1$ | Twice the own-order coefficient in separate average execution-price regressions |

The execution calibration uses additional synthetic pressure, signed-order, and average execution-price observations. These quantities are observed by construction; daily stock prices alone do not identify the cost parameters. The execution equations and noise controls are displayed in the panel. A short return sample can produce a wide drift interval, and near-zero retention can leave impact unidentified. Invalid estimates are shown and cannot be applied automatically.

Applying estimates also uses the fitted company volatilities. The aggregate model-volatility input rescales their relative profile. The **Use estimated company volatilities** option selects between this fitted profile and the fixed profile of the declared scenario. Because drift is common to all companies, changing it leaves relative ranks and normalized weights unchanged in this model.

Liquidation cost $L$, private-inventory dispersion, and the event-amplitude rule remain explicit assumptions. The solver verifies equilibrium conditions for the selected model inputs. If those inputs differ from the generating costs, the resulting strategy is evaluated under the generating costs; that evaluation does not establish an equilibrium under the generating law.

The default **[Index rebalance](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=rebalance)** panel and the parameter panel share these assumptions. The separate reference experiments below retain their own controls for reproducing the paper's normalized calculations.

## Python reproduction

Python 3.9 or newer:

```bash
git clone https://github.com/stone-technologies/forecasting-index-rebalancing.git
cd forecasting-index-rebalancing
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

One command runs the experiments, numerical checks, symbolic identities, and independent trading-cost comparisons. It writes:

- `figures/`: eight principal figures, with PDF and raster/vector versions.
- `results/`: numerical CSV tables, verification JSON, and individual run logs.
- `results/run_manifest.json`: random seeds, package versions, source hashes, sample sizes, and timings.

The complete run uses 2,000 independent allocation trials and 20 timing trials. To shorten the Monte Carlo and timing runs:

```bash
python reproduce.py --quick --output build
```

Quick mode uses 200 allocation trials and three timing trials. It retains the full algebraic, equilibrium, finite-binomial, and original-cost checks, but its Monte Carlo table is not the full-sample paper table.

## Reproduced results

| Experiment | Program | Main output |
| --- | --- | --- |
| Physical inclusion probability and its sampling error | `code/market_cap_prior.py` | `market_cap_prior.pdf` |
| Separating branches and the retention boundary | `code/region_figure.py` | `retention_boundary.pdf` |
| Forecast ranking and optimal effort shares | `code/forecast_experiments.py` | `forecast_ranking_and_allocation.pdf` |
| Twelve-state rank experiment, including pilot overhead | `code/forecast_experiments.py` | `mixed_allocation_pilots.pdf` |
| Independent original-cost comparison | `code/forecast_experiments.py` | `forecast_critical_cost_checks.pdf` |
| Finite corrections and sampling-rate crossover | `code/bounded_corrections.py` | `bounded_sampling_rates.pdf` |
| Execution-cost mechanism | `code/cost_mechanism.py` | `mechanism_displacements.pdf` |
| Jointly solved noisy execution and inventory inference | `code/noisy_execution.py` | `noisy_execution_sensitivity.pdf` |

The normalized game sets $\lambda=\eta_0=\eta_1=1$, $L=2$, and $\phi_0=\phi_1=0$. The shallow branch becomes an equilibrium at

$$\rho_c=2-\sqrt 2\approx0.5857864376.$$

At full retention, the same forecast errors rank differently across the two valid branches:

| Branch | Loss for $A=(\sqrt{0.4},0)$ | Loss for $B=(0,1)$ | Preferred forecast |
| --- | ---: | ---: | --- |
| Steep | 0.14333011 | 0.20648059 | A |
| Shallow | 0.45666989 | 0.29351941 | B |

For the paper's 6,144-draw experiment, 32 pilot draws per state are charged to the total budget. With seed `20261202` and 2,000 repetitions:

| Assessment | Cost-weighted pilot loss / uniform loss | Monte Carlo standard error |
| --- | ---: | ---: |
| Steep, $\rho=1$ | 1.00922749 | 0.00043170 |
| Shallow, $\rho=1$ | 0.92942258 | 0.00044566 |
| Shallow, $\rho=0.6$ | 0.62295945 | 0.00032827 |

Values below one indicate lower expected loss. Pilot allocation can increase loss when its overhead exceeds its benefit. These are constructed numerical comparisons, not trading-performance estimates.

## Reference experiments

The remaining panels expose the paper's calculations separately:

| Panel | Calculation |
| --- | --- |
| [Inclusion probability](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=probability) | Analytical capitalization crossing, Monte Carlo error, and probability errors passed through to orders and costs |
| [Private inventories](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=equilibrium) | Separating slopes, curvature, inventory inference, and the local noisy-execution continuation |
| [Forecast errors](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=forecast) | Mixed forecast errors, bounded and unrestricted corrections, exact zero-curvature handling, and finite-binomial sampling losses |
| [Simulation allocation](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=allocation) | Uniform, oracle, and feasible pilot allocations; the separate $2/3$ rule for the near-critical bound |
| [Return forecasts](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=tracking) | Independent synthetic returns, causal filtering, and daily, sequential-path, and fixed-origin forecast scores |
| [Equations](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=methods) | Assumptions, equations, and notation |

The forecast comparison at $\rho=1$ reproduces the branch-dependent ranking above. The shallow branch reaches $H=0$ at the reference boundary; a finite initial correction still has gain $B|e_0|$ there. In the allocation panel, compare *Shallow branch, ρ = 0.6* with *Steep branch, ρ = 1* to inspect the benefit and cost of preliminary sampling. The browser shows one seeded pilot; the Python table averages 2,000 trials.

The return experiment starts with independent Gaussian returns. Its updating forecast can follow a cumulative path despite having worse daily expected loss than zero. The fixed-origin projection uses only the observed origin state. All return scores are synthetic; no historical fit statistics are used.

The toolbar changes the seed, copies a parameterized link, exports CSV calculations, and restores the defaults. Shared links restore the active panel and inputs.

## Run the demo locally

The site is static HTML, CSS, and JavaScript, with no build step or server computation.

To serve the demo locally:

```bash
python -m http.server 8000 --directory docs
```

Then open `http://localhost:8000`. A local server is required because the browser loads JavaScript modules.

## Verification

```bash
python -m unittest discover -s tests -p 'test_*.py' -v
node tests/check_browser_model.mjs
node tests/check_paper_experiments.mjs
node tests/check_rebalance_model.mjs
node tests/check_calibration.mjs
node tests/check_demo_state.mjs
```

The checks cover joint selection, weight and flow accounting, terminal liquidation, separation of training from evaluation, calibration uncertainty and identification, and general-cost equilibrium verification. The reference checks cover original trading costs, noisy inference, bounded corrections, binomial identities, allocation optimality, filter identities, and JavaScript/Python agreement. GitHub Actions runs the short reproduction on Python 3.9 and 3.12.

To run the actual browser checks locally:

```bash
npm install --no-save playwright@1.62.1
npx playwright install chromium
node tests/smoke_demo.mjs
```

On a Linux machine that lacks browser system libraries, use `npx playwright install --with-deps chromium`. The smoke script starts and stops its own local HTTP server. Set `DEMO_URL` to check a published deployment instead.

GitHub Pages is deployed from `docs/` through `.github/workflows/pages.yml`. The deployment checks the mathematical engine, application state, and browser interactions before publishing. Browser checks cover desktop and mobile layouts, calibration controls, boundary cases, scenario links, and CSV export; screenshots are retained with the workflow run. Deployment artifact names include the run attempt so reruns do not leave duplicate site artifacts.

The browser uses ordinary double precision. The Python verification includes 65- and 85-digit calculations where the curvature approaches zero. NumPy's PCG64 drives the manuscript experiments; the browser uses a separate deterministic Mulberry32/Box–Muller stream. Matching a seed across those two generators does not imply identical random draws.

## Interpretation

The forecast-loss calculation holds the rival's initial prescription, inference rule, and continuation strategy fixed while allowing their actions to respond to the changed history. It measures a unilateral improvement, not the difference between two jointly recalculated equilibria. The correction cap applies to the initial unilateral adjustment; it does not turn the model into an equilibrium with bounded orders.

The noisy-execution controls use the local branch continuous from the noiseless shallow critical point, with $\varepsilon/\varepsilon_*\leq0.10$ and $0\leq\rho-\rho_c\leq0.02$. The posterior coefficient and first-order slope are solved together. The other algebraic critical root and the merging endpoint are not presented as verified equilibria.

The noisy illustration changes only the current forecast coefficient. Later inputs remain exact, and the mixed-date allocation experiment is available with noise turned off.

The inclusion probability is a physical event probability, not an option delta. Public capitalization uncertainty is exogenous to the traders' orders in this paper. Synthetic outcomes demonstrate the mathematics and computational methodology; they do not reproduce historical fit statistics or establish empirical identification of private inventories.

The return experiment illustrates the evaluation issue in Section 7. It does not implement the historical basket construction or claim to reproduce the paper's MSCI figures. Every displayed return and score is generated from the stated synthetic law and seed.

## Files

```text
reproduce.py          single entry point
requirements.txt      numerical dependencies
code/                 model, experiments, and independent audits
docs/                 static interactive demo and methodology
docs/rebalance-model.js complete synthetic review and trading calculation
docs/calibration.js    estimates from training returns and execution observations
tests/                Python tests and cross-language reference checks
```

Generated figures, numerical tables, and local environments are ignored by Git. Each experiment can also be run directly from its corresponding Python file.
