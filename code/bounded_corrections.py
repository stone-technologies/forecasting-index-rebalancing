"""Exact finite-binomial calculations for bounded forecast corrections.

All inputs are constructed. The probabilities are known in the allocation
comparison. No market fitting, simulation, or pilot observations are used.
The finite-binomial oracle is a dynamic program over integer allocations.
"""
from __future__ import annotations

import csv
import heapq
import itertools
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.stats import binom

from region_coefficients import coefficients, normalized_slopes


from paths import OUTPUT_ROOT as ROOT
RESULTS = ROOT / "results" / "bounded"
FIGURES = ROOT / "figures"


def write_csv(filename, rows):
    rows = list(rows)
    with (RESULTS / filename).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def bounded_gain(error, curvature, cap):
    error = np.abs(np.asarray(error, dtype=float))
    if curvature == 0:
        return cap * error
    correction = np.minimum(error / curvature, cap)
    return error * correction - curvature * correction**2 / 2


def binomial_risks(n, probability, loading, cap, curvatures):
    k = np.arange(n + 1)
    mass = binom.pmf(k, n, probability)
    error = loading * (probability - k / n)
    risks = [float(mass @ bounded_gain(error, h, cap)) for h in curvatures]
    absolute_error = float(mass @ np.abs(error))
    variance = float(mass @ error**2)
    return risks, absolute_error, variance, abs(float(mass.sum()) - 1)


def binomial_absolute_error(n, probability):
    """Exact identity for E|Bin(n,p)/n-p|, evaluated in floating point."""
    return 2 * probability * (1 - probability) * binom.pmf(
        math.floor(n * probability), n - 1, probability
    )


def integer_bound_allocation(weights, budget):
    """Minimize sum_j weights[j]/sqrt(n[j]) with n[j] >= 1 integral."""
    counts = np.ones(len(weights), dtype=int)
    heap = [(-a * (1 - 1 / math.sqrt(2)), j) for j, a in enumerate(weights)]
    heapq.heapify(heap)
    for _ in range(budget - len(weights)):
        _, j = heapq.heappop(heap)
        counts[j] += 1
        n = int(counts[j])
        decrease = weights[j] * (1 / math.sqrt(n) - 1 / math.sqrt(n + 1))
        heapq.heappush(heap, (-decrease, j))
    return counts


def integer_finite_risk_oracle(risk_table, budget):
    """Exhaustive dynamic program, without any discrete convexity assumption."""
    states = risk_table.shape[0]
    value = np.full((states + 1, budget + 1), np.inf)
    choice = np.zeros((states + 1, budget + 1), dtype=int)
    value[0, 0] = 0
    for j in range(1, states + 1):
        for total in range(j, budget + 1):
            counts = np.arange(1, total - (j - 1) + 1)
            candidates = value[j - 1, total - counts] + risk_table[j - 1, counts]
            best = int(np.argmin(candidates))
            value[j, total] = candidates[best]
            choice[j, total] = counts[best]
    allocation = np.empty(states, dtype=int)
    total = budget
    for j in range(states, 0, -1):
        allocation[j - 1] = choice[j, total]
        total -= allocation[j - 1]
    assert total == 0
    return allocation, float(value[states, budget])


def compositions(total, parts):
    for cuts in itertools.combinations(range(1, total), parts - 1):
        yield np.diff((0,) + cuts + (total,))


def run():
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    probability = 0.35
    loading = cap = 1.0
    variance = probability * (1 - probability)
    curvatures = [0.005, 0.05, 0.4]
    critical_retention = 2 - math.sqrt(2)
    retention_scenarios = []
    for h in curvatures:
        def difference(rho):
            return coefficients(rho, normalized_slopes(rho)[1])["H"] - h
        rho = brentq(difference, critical_retention + 1e-6, 1)
        retention_scenarios.append({"curvature": h, "retention": rho,
                                    "curvature_residual": difference(rho)})
    write_csv("curvature_scenarios.csv", retention_scenarios)
    counts = np.unique(np.rint(np.geomspace(1, 131072, 79)).astype(int))
    rows = []
    max_mass_error = max_variance_error = max_absolute_identity_error = 0.0
    for n in counts:
        risks, absolute, second, mass_error = binomial_risks(
            int(n), probability, loading, cap, curvatures
        )
        max_mass_error = max(max_mass_error, mass_error)
        max_variance_error = max(max_variance_error, abs(second - variance / n))
        max_absolute_identity_error = max(
            max_absolute_identity_error,
            abs(absolute - binomial_absolute_error(int(n), probability)),
        )
        for h, loss in zip(curvatures, risks):
            quadratic = variance / (2 * h * n)
            envelope = math.sqrt(variance / n)
            assert -1e-14 <= loss <= min(quadratic, absolute) + 1e-12
            assert absolute <= envelope + 1e-12
            rows.append({
                "draws": int(n), "probability": probability,
                "loading": loading, "correction_cap": cap, "curvature": h,
                "expected_bounded_gain": loss,
                "worst_branch_expected_gain": absolute,
                "jensen_envelope": envelope,
                "interior_probability_asymptotic": math.sqrt(2 * variance / (math.pi * n)),
                "fixed_curvature_quadratic": quadratic,
                "crossover_scale": variance / h**2,
            })
    write_csv("finite_binomial_rates.csv", rows)

    probabilities = np.array([0.10, 0.35, 0.60, 0.85])
    state_weights = np.array([0.10, 0.20, 0.30, 0.40])
    caps = np.array([0.25, 0.50, 0.75, 1.00])
    loadings = np.array([1.0, -1.5, 0.7, 1.2])
    multipliers = state_weights * caps * np.abs(loadings)
    bound_weights = multipliers * np.sqrt(probabilities * (1 - probabilities))
    budgets = [16, 32, 64, 128, 256, 512]
    risk_table = np.full((len(probabilities), max(budgets) + 1), np.nan)
    for j, p in enumerate(probabilities):
        risk_table[j, 1:] = [
            multipliers[j] * binomial_absolute_error(n, p)
            for n in range(1, max(budgets) + 1)
        ]
    allocation_rows = []
    state_rows = []
    for j, p in enumerate(probabilities):
        state_rows.append({
            "state": j + 1, "probability": p, "state_weight": state_weights[j],
            "correction_cap": caps[j], "loading": loadings[j],
            "jensen_weight": bound_weights[j],
            "continuous_bound_fraction": bound_weights[j]**(2 / 3) / np.sum(bound_weights**(2 / 3)),
        })
    write_csv("allocation_states.csv", state_rows)
    for budget in budgets:
        oracle, oracle_loss = integer_finite_risk_oracle(risk_table, budget)
        equal = np.full(len(probabilities), budget // len(probabilities))
        bound = integer_bound_allocation(bound_weights, budget)
        for name, allocation in [
            ("uniform", equal), ("integer_bound_optimum", bound),
            ("finite_binomial_oracle", oracle),
        ]:
            loss = float(risk_table[np.arange(len(probabilities)), allocation].sum())
            jensen = float(np.sum(bound_weights / np.sqrt(allocation)))
            assert loss <= jensen + 1e-13
            assert loss >= oracle_loss - 1e-13
            allocation_rows.append({
                "budget": budget, "method": name,
                **{f"n_{j+1}": int(allocation[j]) for j in range(len(allocation))},
                "exact_worst_branch_loss": loss, "jensen_bound": jensen,
                "loss_ratio_to_finite_binomial_oracle": loss / oracle_loss,
                "continuous_jensen_minimum": float(np.sum(bound_weights**(2 / 3))**1.5 / math.sqrt(budget)),
            })
    write_csv("allocation_comparison.csv", allocation_rows)

    small_budget = 20
    oracle, oracle_value = integer_finite_risk_oracle(risk_table, small_budget)
    allocations = list(compositions(small_budget, len(probabilities)))
    brute_value = min(float(risk_table[np.arange(len(probabilities)), n].sum()) for n in allocations)
    bound_counts = integer_bound_allocation(bound_weights, small_budget)
    bound_value = float(np.sum(bound_weights / np.sqrt(bound_counts)))
    brute_bound = min(float(np.sum(bound_weights / np.sqrt(n))) for n in allocations)
    assert abs(oracle_value - brute_value) < 1e-13
    assert abs(bound_value - brute_bound) < 1e-13
    assert max_mass_error < 1e-9
    assert max_variance_error < 1e-12
    assert max_absolute_identity_error < 1e-12

    selected = [r for r in allocation_rows if r["budget"] == 128]
    table = [
        r"\begin{tabular}{lcrr}", r"\toprule",
        r"Allocation & Counts & Exact loss & Loss/oracle\\", r"\midrule",
    ]
    labels = {"uniform": "Uniform", "integer_bound_optimum": "Bound optimum",
              "finite_binomial_oracle": "Finite-binomial optimum"}
    for row in selected:
        ns = ",".join(str(row[f"n_{j+1}"]) for j in range(len(probabilities)))
        table.append(f"{labels[row['method']]} & $({ns})$ & {row['exact_worst_branch_loss']:.6f} & {row['loss_ratio_to_finite_binomial_oracle']:.4f}\\\\")
    table.extend([r"\bottomrule", r"\end{tabular}"])
    (RESULTS / "allocation_table.tex").write_text("\n".join(table) + "\n")

    plt.rcParams.update({
        "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "savefig.bbox": "tight", "axes.grid": True,
        "grid.alpha": 0.20, "axes.axisbelow": True,
    })
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.95), gridspec_kw={"width_ratios": [1, 1.65]})
    x = np.geomspace(0.005, 100, 500)
    normalized_gain = np.where(x <= 1, 1 - x / 2, 1 / (2 * x))
    axes[0].semilogx(x, normalized_gain, color="#168477", linewidth=2.1)
    axes[0].axvline(1, color="0.4", linestyle=":", linewidth=1)
    axes[0].axhline(1, color="0.5", linestyle="--", linewidth=1)
    axes[0].set(xlabel=r"$HB/|\delta|$", ylabel=r"$G_B(-\delta,H)/(B|\delta|)$",
                title="A  Finite-correction crossover", ylim=(0, 1.07))
    axes[0].text(.015, .14, "Cap binds", fontsize=8.5)
    axes[0].text(2.2, .70, "Quadratic\nregime", fontsize=8.5)
    colors = ["#168477", "#245984", "#BC6333"]
    for h, color in zip(curvatures, colors):
        subset = [r for r in rows if r["curvature"] == h]
        axes[1].loglog(counts, [r["expected_bounded_gain"] for r in subset],
                       color=color, linewidth=1.8, label=f"H = {h:g}")
    subset = [r for r in rows if r["curvature"] == curvatures[0]]
    axes[1].loglog(counts, [r["worst_branch_expected_gain"] for r in subset],
                   color="black", linewidth=1.5, label="Worst branch")
    axes[1].loglog(counts, [r["jensen_envelope"] for r in subset],
                   color="0.45", linestyle="--", linewidth=1.2, label="Jensen bound")
    axes[1].loglog(counts, variance / (2 * .05 * counts),
                   color="#245984", linestyle=":", linewidth=1.4,
                   label="Quadratic, H = 0.05")
    axes[1].set(xlabel="Bernoulli draws n", ylabel="Expected bounded gain",
                title="B  Exact finite-binomial losses")
    axes[1].legend(frameon=False, fontsize=7.3, loc="lower left", ncol=2,
                   columnspacing=.9, handlelength=2)
    fig.tight_layout(w_pad=2)
    fig.savefig(FIGURES / "bounded_sampling_rates.pdf")
    fig.savefig(FIGURES / "bounded_sampling_rates.png", dpi=210)
    plt.close(fig)

    report = {
        "method": "Finite binomial sums and exact integer dynamic programming, evaluated in IEEE double precision",
        "synthetic_inputs": True, "probability": probability,
        "loading": loading, "correction_cap": cap, "curvatures": curvatures,
        "verified_shallow_retention_scenarios": retention_scenarios,
        "draw_counts": counts.tolist(), "monte_carlo_used": False,
        "probability_mass_max_error": max_mass_error,
        "bernoulli_variance_identity_max_error": max_variance_error,
        "absolute_error_identity_max_error": max_absolute_identity_error,
        "dp_exhaustive_comparison_budget": small_budget,
        "dp_exhaustive_error": abs(oracle_value - brute_value),
        "integer_bound_exhaustive_error": abs(bound_value - brute_bound),
        "allocation_comparison": selected,
        "allocation_scope": "Known probabilities, unit draw costs, integer n_j >= 1, current-only shared public errors. The bound optimizer minimizes the Jensen envelope, not exact finite-binomial risk.",
        "rate_scope": "A fixed correction cap and loading, interior fixed probability, with the positive shallow-branch curvature set approaching zero. This is a unilateral correction with prescribed rival rules.",
    }
    (RESULTS / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in [
        "probability_mass_max_error", "bernoulli_variance_identity_max_error",
        "absolute_error_identity_max_error", "dp_exhaustive_error",
        "integer_bound_exhaustive_error", "allocation_comparison",
    ]}, indent=2))


if __name__ == "__main__":
    run()
