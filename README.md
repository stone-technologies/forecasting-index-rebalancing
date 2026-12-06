# Forecasting Index Rebalancing with Private Inventories

Reproduction code and an interactive companion to the paper by Khizar Qureshi and Jose Blanchet.

**[Open the interactive demo](https://stone-technologies.github.io/forecasting-index-rebalancing/)** · **[Model and methodology](docs/methodology.md)**

All inputs in this repository are constructed or simulated. The Python programs reproduce the paper's theoretical and numerical experiments. The browser demo connects inclusion probabilities to orders, inventory inference, forecast losses, and simulation effort. A separate synthetic return experiment shows why a close cumulative fit need not imply useful daily or fixed-origin predictions.

The historical MSCI and cross-index event studies require their underlying observations and are outside this simulation package. No historical prices, security identifiers, holdings, proprietary datasets, API keys, or data-service connections are included.

## Run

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

## Interactive demo

The companion is organized as a guided sequence: **Overview → Probability → Equilibrium → Forecast loss → Simulation budget → Tracking vs prediction → Methods**. Each experiment includes live calculations, mathematical interpretation, and scenarios that isolate a finding. The design adapts to desktop and mobile screens.

The site is static HTML, CSS, and JavaScript, with no build step or server computation. Every calculation runs in the visitor's browser.

- **[Probability](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=probability):** physical capitalization-crossing probabilities, seeded Gaussian draws, and illustrative log-capitalization paths. The horizon ends at the reference date. The same probability enters the current benchmark coefficient and the later conditional mean; the resulting order and loss calculations use their combined loading.
- **[Equilibrium](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=equilibrium):** steep and shallow separating branches, curvature, inventory inference, and the locally verified noisy-execution continuation. The mean-order response stays regular at the shallow branch's curvature boundary.
- **[Forecast loss](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=forecast):** current, later, and conditional-mean errors; unrestricted correction gains; a finite initial-correction cap; exact finite-binomial sampling losses. At the verified zero-curvature boundary, the bounded calculation remains available and the unrestricted problem is identified separately.
- **[Simulation budget](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=allocation):** uniform, known-weight oracle, and feasible pilot allocations over twelve synthetic rank states, plus the distinct allocation rule for the uniform near-critical bound. The browser pilot is one seeded realization; the Python paper table averages 2,000 trials.
- **[Tracking vs prediction](https://stone-technologies.github.io/forecasting-index-rebalancing/?tab=tracking):** simulated return paths, a filter that uses only previous observations, and separate daily, sequential cumulative, and fixed-origin scores. A martingale null makes the distinction visible without market data.

Use the scenario controls, generate a new seeded sample, copy a parameterized link, or export the parameters and calculations as CSV. Shared links restore the active experiment and all inputs. The **Methods** panel includes the model sequence, assumptions, scope, and a notation table. The displayed capitalization paths are an independent illustrative sample; the inclusion-frequency estimate uses all terminal draws.

### Suggested walkthrough

1. **Start with the public forecast.** In Probability, choose *At the inclusion threshold*, then change the horizon and draw count. Compare the analytical probability, simulated frequency, and Wilson interval. Follow the probability through the benchmark coefficients into the mean order and the gain from correcting its approximation.
2. **Separate common forecast revisions from unilateral corrections.** In Equilibrium, switch between steep and shallow branches. Inspect the exact boundary and the below-boundary candidate. Enable noisy execution to see what remains private after an observed order.
3. **Inspect the value of an error.** In Forecast loss, load *Approaching the retention boundary* and change the correction cap. At the exact boundary the initial gain is $B|e_0|$; sufficiently small errors at a fixed positive curvature still have quadratic cost. The full-retention comparison below the charts shows the reversal in forecast ranking.
4. **Allocate computation.** In Simulation budget, compare *Targeted simulation near the boundary* with *When pilot overhead dominates*. Both charge all preliminary draws to the budget. Compare the fixed-assessment square-root allocation with the $2/3$-power rule for the uniform bounded objective. These optimize different losses.
5. **Challenge a close cumulative fit.** In Tracking vs prediction, begin with the martingale experiment. Compare the accumulated, updating forecast with its daily errors and the forecast frozen at its origin. Change the filter settings and generate a new sample. A visually close cumulative path alone does not establish predictive improvement.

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
node tests/check_demo_state.mjs
```

The checks cover equilibrium admissibility, the excluded zero-slope root, independent original trading costs, the joint noisy posterior and slope equations, exact finite-binomial identities, integer allocation optimality and budget conservation, and agreement between JavaScript and Python reference calculations. The paper-experiment checks additionally verify probability-to-order sensitivities, the bounded zero-curvature limit, the uniform allocation objective, and the return-filter identities. GitHub Actions runs the short reproduction on Python 3.9 and 3.12.

To run the actual browser checks locally:

```bash
npm install --no-save playwright@1.62.1
npx playwright install chromium
node tests/smoke_demo.mjs
```

On a Linux machine that lacks browser system libraries, use `npx playwright install --with-deps chromium`. The smoke script starts and stops its own local HTTP server. Set `DEMO_URL` to check a published deployment instead.

GitHub Pages is deployed from `docs/` through `.github/workflows/pages.yml`. The deployment checks the mathematical engine, application state, and actual browser interactions before publishing. Browser checks cover desktop and mobile layouts, boundary cases, scenario links, and CSV export; screenshots are retained with the workflow run. Deployment artifact names include the run attempt, so rerunning a workflow cannot leave two matching site artifacts.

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
tests/                Python tests and cross-language reference checks
```

Generated figures, numerical tables, and local environments are ignored by Git. Each experiment can also be run directly from its corresponding Python file.
