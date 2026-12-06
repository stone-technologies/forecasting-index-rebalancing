"""Reproduce the forecast and computation experiments.

All economic parameters and public rank states below are constructed examples.
No inventory or execution parameter is estimated from market data.  Pilots are
independent of production and are charged to the total simulation budget.
Repeated allocation trials use the exact binomial distribution of an average of
independent rank indicators.  Separate timing trials actually simulate ranks.

Run from any directory with Python 3, NumPy, SciPy, Matplotlib and mpmath.
"""
from __future__ import annotations

import argparse
import csv
import heapq
import json
import math
import os
import platform
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import ndtr

from paths import OUTPUT_ROOT as ROOT
from region_coefficients import coefficients, normalized_polynomial, normalized_slopes

RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
COLORS = {"steep": "#245984", "shallow": "#168477", "bounded": "#BC6333"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42,
                     "savefig.bbox": "tight"})


def write_csv(name, rows):
    rows = list(rows)
    with (RESULTS / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def rank_primitives():
    idx = np.arange(24)
    return (-0.6 + 1.2 * idx / 23.0, 0.6 + 0.4 * idx / 23.0,
            0.65 + 0.3 * (1.0 + np.cos(2 * np.pi * idx / 24.0)) / 2)


def rank_probability(gaps, nodes_count):
    """P(at most nine eligible rivals exceed candidate), by conditional DP.

    Conditional on the candidate, rival exceedance/eligibility indicators are
    independent.  The DP retains counts 0,...,9 and discards the upper tail.
    Gauss-Hermite integrates the candidate's N(gap, .7**2) distribution.
    """
    nodes, weights = hermgauss(nodes_count)
    rival_mean, rival_sd, eligibility = rank_primitives()
    candidate = np.asarray(gaps)[:, None] + .7 * np.sqrt(2.) * nodes
    beat = eligibility * ndtr((rival_mean - candidate[:, :, None]) / rival_sd)
    distribution = np.zeros((len(gaps), nodes_count, 10))
    distribution[:, :, 0] = 1.
    for rival in range(24):
        q = beat[:, :, rival]
        nxt = distribution * (1. - q[:, :, None])
        nxt[:, :, 1:] += distribution[:, :, :-1] * q[:, :, None]
        distribution = nxt
    return distribution.sum(axis=2) @ weights / np.sqrt(np.pi)


def rank_draws(gaps, counts, rng):
    rival_mean, rival_sd, eligibility = rank_primitives()
    estimates = np.empty(len(gaps))
    for j, (gap, count) in enumerate(zip(gaps, counts)):
        count = int(count)
        candidate = gap + .7 * rng.standard_normal(count)
        rivals = rival_mean + rival_sd * rng.standard_normal((count, 24))
        eligible = rng.random((count, 24)) < eligibility
        estimates[j] = (((rivals > candidate[:, None]) & eligible).sum(axis=1) <= 9).mean()
    return estimates


def integer_allocations(weights, budget, minimum=1):
    """Exact separable integer minimizers of sum_j w_j/n_j, in batches.

    A marginal-gain threshold identifies all but the tied final draws.  A greedy
    completion handles those draws and floating-point ties.  The function is
    checked against a heap-based marginal-gain allocation below.
    """
    weights = np.asarray(weights, dtype=float)
    one = weights.ndim == 1
    w = np.atleast_2d(weights)
    rows, states = w.shape
    if np.any(w <= 0) or minimum < 1 or budget < states * minimum:
        raise ValueError("Positive weights and a feasible positive minimum are required")
    if budget == states * minimum:
        n = np.full(w.shape, minimum, dtype=np.int64)
        return n[0] if one else n
    w = w / w.max(axis=1, keepdims=True)
    low = np.zeros(rows)
    high = w.max(axis=1) / (minimum * (minimum + 1.)) * 1.01
    for _ in range(52):
        mid = (low + high) / 2.
        threshold_count = (np.sqrt(1. + 4. * w / mid[:, None]) - 1.) / 2.
        n = np.maximum(minimum, np.ceil(threshold_count)).astype(np.int64)
        over = n.sum(axis=1) > budget
        low[over] = mid[over]
        high[~over] = mid[~over]
    n = np.maximum(minimum, np.ceil((np.sqrt(1. + 4. * w / high[:, None]) - 1.) / 2.)).astype(np.int64)
    if np.any(n.sum(axis=1) > budget):
        raise AssertionError("Threshold search did not find a feasible allocation")
    remaining = budget - n.sum(axis=1)
    while np.any(remaining):
        active = np.flatnonzero(remaining)
        gain = w[active] / (n[active] * (n[active] + 1.))
        column = gain.argmax(axis=1)
        n[active, column] += 1
        remaining[active] -= 1
    assert np.all(n.sum(axis=1) == budget)
    return n[0] if one else n


def check_integer_allocations():
    rng = np.random.default_rng(1917)
    largest_gap = 0.
    for _ in range(80):
        states = int(rng.integers(2, 15))
        minimum = int(rng.integers(1, 6))
        budget = int(rng.integers(states * minimum, states * minimum + 200))
        w = np.exp(rng.normal(0., 2., states))
        n = np.full(states, minimum, dtype=int)
        heap = [(-w[j] / (n[j] * (n[j] + 1.)), j) for j in range(states)]
        heapq.heapify(heap)
        for _ in range(budget - states * minimum):
            _, j = heapq.heappop(heap)
            n[j] += 1
            heapq.heappush(heap, (-w[j] / (n[j] * (n[j] + 1.)), j))
        candidate = integer_allocations(w, budget, minimum)
        gap = abs(float(np.sum(w / n) - np.sum(w / candidate)))
        largest_gap = max(largest_gap, gap)
        if gap > 1e-12 * max(1., np.sum(w / n)):
            raise AssertionError("Threshold and independent heap allocation differ")
    return largest_gap


def branch_comparison():
    rows, curve = [], []
    critical = 2. - np.sqrt(2.)
    for name, s in zip(("steep", "shallow"), normalized_slopes(1.)):
        p = coefficients(1., s)
        loss_a = .4 / (2. * p["H"])
        loss_b = (p["tau"] - 1.) ** 2 / (2. * p["H"]) + 1. / (2. * p["h"])
        share = 1. / (1. + np.sqrt((1. - p["tau"]) ** 2 + p["H"] / p["h"]))
        rows.append(dict(branch=name, rho=1., slope=s, curvature=p["H"],
                         tau=p["tau"], error_A_squared=.4, error_B_squared=1.,
                         loss_A=loss_a, loss_B=loss_b,
                         strategic_preference="A" if loss_a < loss_b else "B",
                         oracle_current_share=share))
    for rho in np.linspace(critical + 1e-5, 1., 500):
        for branch, s in zip(("steep", "shallow"), normalized_slopes(rho)):
            p = coefficients(rho, s)
            share = 1. / (1. + np.sqrt((1. - p["tau"]) ** 2 + p["H"] / p["h"]))
            curve.append(dict(rho=rho, branch=branch, current_share=share,
                              curvature=p["H"], tau=p["tau"]))
    write_csv("forecast_method_ranking.csv", rows)
    write_csv("mixed_allocation_branch_curve.csv", curve)
    fig, axes = plt.subplots(1, 2, figsize=(10., 3.25))
    ax = axes[0]
    x = np.arange(2)
    for offset, method, color in ((-.18, "A", "#245984"), (.18, "B", "#A9B7C1")):
        heights = [r["loss_" + method] for r in rows]
        bars = ax.bar(x + offset, heights, width=.34, label="Forecast " + method, color=color)
        for bar, height in zip(bars, heights):
            ax.text(bar.get_x() + bar.get_width() / 2., height + .012,
                    f"{height:.3f}", ha="center", fontsize=9)
    ax.set_xticks(x, ["Steep branch", "Shallow branch"])
    ax.set_ylim(0, .53)
    ax.set_ylabel("Unilateral forecast loss")
    ax.set_title("A  Forecast ranking depends on the branch")
    ax.legend(frameon=False, fontsize=9)
    ax = axes[1]
    for branch in ("steep", "shallow"):
        data = [r for r in curve if r["branch"] == branch]
        ax.plot([r["rho"] for r in data], [r["current_share"] for r in data],
                color=COLORS[branch], label=branch.capitalize(), lw=2.)
    ax.axhline(.5, color=".6", ls=":", lw=1.)
    ax.set_xlim(critical, 1.)
    ax.set_ylim(.48, 1.02)
    ax.set_xlabel(r"Pressure retention $\rho$")
    ax.set_ylabel("Oracle share for current forecast")
    ax.set_title("B  Inference changes the allocation")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout(w_pad=3.)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / ("forecast_ranking_and_allocation." + suffix), dpi=180)
    plt.close(fig)
    return rows


def allocation_experiment(repetitions):
    rng = np.random.default_rng(20261202)
    six_gaps = np.array([-1.2, -.75, -.3, .15, .6, 1.05])
    gaps = np.tile(six_gaps, 2)
    t0 = time.perf_counter()
    p128 = rank_probability(gaps, 128)
    p = rank_probability(gaps, 256)
    reference_seconds = time.perf_counter() - t0
    reference_gap = float(np.max(np.abs(p - p128)))
    if reference_gap > 1e-10:
        raise AssertionError("Rank quadrature did not converge to the specified tolerance")
    a = np.r_[np.ones(6), np.zeros(6)]
    b = 1. - a
    pi = np.full(12, 1. / 12.)
    write_csv("mixed_public_states.csv", [dict(state=j + 1, gap=gaps[j], probability=p[j],
              state_weight=pi[j], current_loading=a[j], later_loading=b[j]) for j in range(12)])
    scenarios = [("full_steep", 1., 0), ("full_shallow", 1., 1), ("near_shallow", .6, 1)]
    budgets = [480, 768, 1536, 3072, 6144, 12288]
    pilot = 32
    pilot_total = pilot * len(p)
    rows, allocation_rows = [], []
    methods = ("uniform", "oracle", "probability_pilot", "incentive_pilot")
    for scenario, rho, index in scenarios:
        coeff = coefficients(rho, normalized_slopes(rho)[index])
        K = (a + (1. - coeff["tau"]) * b) ** 2 / (2. * coeff["H"]) + b * b / (2. * coeff["h"])
        w = pi * p * (1. - p) * K
        for budget in budgets:
            success = rng.binomial(pilot, p, size=(repetitions, len(p)))
            smoothed = (success + .5) / (pilot + 1.)
            estimated_variance = smoothed * (1. - smoothed)
            remaining = budget - pilot_total
            minimum = max(1, int(np.floor(.1 * remaining / len(p))))
            allocations = {
                "uniform": np.tile(integer_allocations(np.ones(len(p)), budget), (repetitions, 1)),
                "oracle": np.tile(integer_allocations(w, budget), (repetitions, 1)),
                "probability_pilot": integer_allocations(pi * estimated_variance, remaining, minimum),
                "incentive_pilot": integer_allocations(pi * estimated_variance * K, remaining, minimum),
            }
            expected, realized = {}, {}
            for method in methods:
                n = allocations[method]
                pilot_cost = pilot_total if method.endswith("pilot") else 0
                assert np.all(n.sum(axis=1) + pilot_cost == budget)
                estimates = rng.binomial(n, p) / n
                expected[method] = np.sum(w / n, axis=1)
                realized[method] = np.sum(pi * K * (estimates - p) ** 2, axis=1)
            uniform_expected = expected["uniform"][0]
            for method in methods:
                x, y, n = expected[method], realized[method], allocations[method]
                pilot_cost = pilot_total if method.endswith("pilot") else 0
                rows.append(dict(scenario=scenario, rho=rho,
                    branch="steep" if index == 0 else "shallow", budget=budget, method=method,
                    pilot_draws=pilot_cost, production_draws=budget - pilot_cost,
                    repetitions=repetitions, expected_loss_mean=float(x.mean()),
                    expected_loss_se=float(x.std(ddof=1) / np.sqrt(repetitions)),
                    expected_loss_ratio_uniform=float(x.mean() / uniform_expected),
                    expected_loss_ratio_uniform_se=float(x.std(ddof=1) / np.sqrt(repetitions) / uniform_expected),
                    expected_loss_ratio_q10=float(np.quantile(x / uniform_expected, .1)),
                    expected_loss_ratio_q90=float(np.quantile(x / uniform_expected, .9)),
                    probability_expected_better_uniform=float(np.mean(x < uniform_expected)),
                    realized_loss_mean=float(y.mean()),
                    realized_loss_se=float(y.std(ddof=1) / np.sqrt(repetitions)),
                    realized_loss_q10=float(np.quantile(y, .1)),
                    realized_loss_q90=float(np.quantile(y, .9)),
                    probability_realized_better_independent_uniform=float(np.mean(y < realized["uniform"]))
                        if method != "uniform" else float("nan"),
                    mean_current_production_share=float((n[:, :6].sum(axis=1) / n.sum(axis=1)).mean())))
                if budget in (1536, 6144):
                    for j in range(len(p)):
                        allocation_rows.append(dict(scenario=scenario, budget=budget, method=method,
                            state=j + 1, mean_production_draws=float(n[:, j].mean()),
                            q10_production_draws=float(np.quantile(n[:, j], .1)),
                            q90_production_draws=float(np.quantile(n[:, j], .9)), true_weight=w[j]))
    write_csv("mixed_allocation.csv", rows)
    write_csv("mixed_allocation_counts.csv", allocation_rows)
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.15), sharey=True)
    line_styles = {"oracle": ("#777777", ":"), "probability_pilot": ("#A05D45", "--"),
                   "incentive_pilot": ("#245984", "-")}
    labels = {"oracle": "Known-weight oracle", "probability_pilot": "Probability pilot", "incentive_pilot": "Cost-weighted pilot"}
    for ax, (scenario, rho, index), title in zip(axes, scenarios,
            ("Full retention, steep", "Full retention, shallow", r"Near boundary, shallow ($\rho=0.6$)")):
        for method, (color, style) in line_styles.items():
            data = [r for r in rows if r["scenario"] == scenario and r["method"] == method]
            x = np.array([r["budget"] for r in data])
            y = np.array([r["expected_loss_ratio_uniform"] for r in data])
            ax.plot(x, y, color=color, ls=style, marker="o", ms=3.5, label=labels[method])
            if method == "incentive_pilot":
                low = [r["expected_loss_ratio_q10"] for r in data]
                high = [r["expected_loss_ratio_q90"] for r in data]
                ax.fill_between(x, low, high, color=color, alpha=.14)
        ax.axhline(1., color=".4", lw=1.)
        ax.set_xscale("log", base=2)
        ax.set_xticks([480, 1536, 6144, 12288], ["480", "1,536", "6,144", "12,288"], rotation=20)
        ax.set_ylim(.35, 5.1)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Total rank draws, including pilot")
    axes[0].set_ylabel("Expected loss relative to uniform")
    axes[0].legend(frameon=False, fontsize=8)
    fig.tight_layout(w_pad=1.2)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / ("mixed_allocation_pilots." + suffix), dpi=180)
    plt.close(fig)
    table = [r"\begin{tabular}{llrrr}", r"\toprule",
             r"Assessment & Total draws & Probability pilot & Cost-weighted pilot & Oracle \\", r"\midrule"]
    for scenario, _, _ in scenarios:
        for budget in (480, 1536, 6144):
            data = {r["method"]: r for r in rows if r["scenario"] == scenario and r["budget"] == budget}
            label = {"full_steep": "Full, steep", "full_shallow": "Full, shallow", "near_shallow": "$\\rho=0.6$, shallow"}[scenario]
            table.append(f"{label} & {budget:,} & {data['probability_pilot']['expected_loss_ratio_uniform']:.3f} & "
                         f"{data['incentive_pilot']['expected_loss_ratio_uniform']:.3f} & {data['oracle']['expected_loss_ratio_uniform']:.3f} " + r"\\")
    table += [r"\bottomrule", r"\end{tabular}"]
    (RESULTS / "mixed_allocation_table.tex").write_text("\n".join(table) + "\n")
    return rows, dict(quadrature_max_128_256_difference=reference_gap,
                     reference_seconds=reference_seconds, pilot_per_state=pilot,
                     pilot_total=pilot_total, repetitions=repetitions,
                     probability_min=float(p.min()), probability_max=float(p.max()))


def timing_experiment(repetitions=20):
    rng = np.random.default_rng(303151)
    gaps = np.tile(np.array([-1.2, -.75, -.3, .15, .6, 1.05]), 2)
    p = rank_probability(gaps, 256)
    a = np.r_[np.ones(6), np.zeros(6)]
    b = 1. - a
    coeff = coefficients(.6, normalized_slopes(.6)[1])
    K = (a + (1. - coeff["tau"]) * b) ** 2 / (2. * coeff["H"]) + b * b / (2. * coeff["h"])
    budget, pilot_total, minimum = 6144, 384, 48
    rows = []
    # Warm up numerical routines before collecting elapsed times.
    rank_draws(gaps, np.full(12, 32), rng)
    for repeat in range(repetitions):
        for method in ("uniform", "probability_pilot", "incentive_pilot"):
            start = time.perf_counter()
            if method == "uniform":
                pilot_done = start
                n = integer_allocations(np.ones(12), budget)
            else:
                estimates = rank_draws(gaps, np.full(12, 32), rng)
                smoothed = (estimates * 32. + .5) / 33.
                pilot_done = time.perf_counter()
                w = smoothed * (1. - smoothed)
                if method == "incentive_pilot":
                    w = w * K
                n = integer_allocations(w, budget - pilot_total, minimum)
            allocation_done = time.perf_counter()
            rank_draws(gaps, n, rng)
            end = time.perf_counter()
            rows.append(dict(repeat=repeat, method=method, budget=budget,
                pilot_draws=0 if method == "uniform" else pilot_total,
                production_draws=int(n.sum()), pilot_seconds=pilot_done - start,
                allocation_seconds=allocation_done - pilot_done,
                production_seconds=end - allocation_done, total_seconds=end - start))
    write_csv("mixed_allocation_timing_trials.csv", rows)
    summary = []
    for method in ("uniform", "probability_pilot", "incentive_pilot"):
        data = [r for r in rows if r["method"] == method]
        record = dict(method=method, repetitions=repetitions, budget=budget)
        for quantity in ("pilot_seconds", "allocation_seconds", "production_seconds", "total_seconds"):
            vals = [r[quantity] for r in data]
            record[quantity + "_median"] = float(np.median(vals))
            record[quantity + "_p90"] = float(np.quantile(vals, .9))
        summary.append(record)
    write_csv("mixed_allocation_timing_summary.csv", summary)
    return summary


def mp_shallow(rho):
    a2, a1, a0 = normalized_polynomial(rho)
    steep = (-a1 - mp.sqrt(a1 * a1 - 4 * a2 * a0)) / (2 * a2)
    return a0 / (a2 * steep)


def original_cost(p, theta, rival_theta, own_a, rival_a, own_u, rival_u, alpha0, alpha1):
    """Original discretionary and compulsory-liquidation costs, normalized case.

    This function does not call the profiled derivative or certificate formulas.
    """
    half = mp.mpf(".5")
    x, z = theta + own_a, rival_theta + rival_a
    y1 = p["rho"] * (own_a + rival_a)
    x2, z2 = x + own_u, z + rival_u
    y2 = p["rho"] * (y1 + own_u + rival_u)
    date0 = half * own_a * own_a + half * own_a * (own_a + rival_a) - alpha0 * x
    date1 = (half * own_u * own_u + own_u * y1
             + half * own_u * (own_u + rival_u) - alpha1 * x2)
    terminal = -x2 * y2 + half * x2 * (x2 + z2) + x2 * x2
    return date0 + date1 + terminal


def stress_case(distance, delta0, delta1, omega, bound):
    mp.mp.dps = 85
    critical = 2 - mp.sqrt(2)
    rho = critical + mp.mpf(str(distance))
    p = coefficients(rho, mp_shallow(rho))
    m = (mp.mpf(".3"), mp.mpf("-.2"))
    theta, sigma = mp.mpf(".4"), mp.mpf(".7")
    alpha0_tilde = mp.mpf(".2")
    future = (mp.mpf("-.3"), mp.mpf(".5"))
    prob = (mp.mpf(".4"), mp.mpf(".6"))
    d0, d1, law = map(lambda x: mp.mpf(str(x)), (delta0, delta1, omega))
    mean_tilde = sum(q * f for q, f in zip(prob, future)) - law
    mat = mp.matrix([[p["mean_diag"], p["mean_off"]], [p["mean_off"], p["mean_diag"]]])
    rhs = mp.matrix([alpha0_tilde - p["F"] * mean_tilde - p["P"] * m[i] - p["Q"] * m[1 - i]
                     for i in range(2)])
    centers = mp.lu_solve(mat, rhs)
    initial = centers[0] + p["s"] * (theta - m[0])
    alpha0 = alpha0_tilde + d0
    max_last_curvature_error = mp.mpf(0)

    def evaluate(own_a, old_continuation=False):
        nonlocal max_last_curvature_error
        total = mp.mpf(0)
        # Two nodes reproduce the normal inventory's first two moments.  The
        # integrand is quadratic, so this is exact, not a normality approximation.
        for rival_theta in (m[1] - sigma, m[1] + sigma):
            rival_a = centers[1] + p["s"] * (rival_theta - m[1])
            inferred_x = m[0] + (own_a - centers[0]) / p["s"] + own_a
            rival_x = rival_theta + rival_a
            y1 = rho * (own_a + rival_a)
            for f, probability in zip(future, prob):
                rival_u = p["k"] * rival_x + p["ell"] * inferred_x + p["g"] * y1 + p["beta"] * f
                final_coefficient = f if old_continuation else f + d1
                def own_cost(u):
                    return original_cost(p, theta, rival_theta, own_a, rival_a,
                                         u, rival_u, alpha0, final_coefficient)
                zero, plus, minus = own_cost(0), own_cost(1), own_cost(-1)
                curvature = plus + minus - 2 * zero
                gradient = (plus - minus) / 2
                max_last_curvature_error = max(max_last_curvature_error, abs(curvature - p["h"]))
                own_u = -gradient / curvature
                actual = original_cost(p, theta, rival_theta, own_a, rival_a,
                                       own_u, rival_u, alpha0, f + d1)
                total += probability * actual / 2
        return total

    center, plus, minus = evaluate(initial), evaluate(initial + 1), evaluate(initial - 1)
    direct_H = plus + minus - 2 * center
    direct_e = (plus - minus) / 2
    best = initial - direct_e / direct_H
    old_cost = evaluate(initial, old_continuation=True)
    direct_gain = old_cost - evaluate(best)
    e = -d0 + (p["tau"] - 1) * d1 + p["F"] * law
    predicted = e * e / (2 * p["H"]) + d1 * d1 / (2 * p["h"])
    B = mp.mpf(str(bound))
    correction = max(-B, min(B, -direct_e / direct_H))
    bounded_gain = old_cost - evaluate(initial + correction)
    profiled_bounded = (e * e / (2 * p["H"]) if abs(e) <= p["H"] * B
                        else B * abs(e) - p["H"] * B * B / 2)
    predicted_bounded = profiled_bounded + d1 * d1 / (2 * p["h"])
    kappa = (856 + 704 * mp.sqrt(2)) / 577
    result = dict(distance=float(distance), rho=float(rho), slope=float(p["s"]),
        curvature=float(p["H"]), last_curvature=float(p["h"]), tau=float(p["tau"]),
        delta0=float(d0), delta1=float(d1), omega=float(law), residual=float(e),
        direct_residual=float(direct_e), best_first_correction=float(best - initial),
        direct_cost_reduction=float(direct_gain), certificate=float(predicted),
        relative_certificate_error=float(abs(direct_gain - predicted) / max(abs(predicted), mp.mpf("1e-70"))),
        absolute_curvature_error=float(abs(direct_H - p["H"])),
        relative_curvature_error=float(abs(direct_H - p["H"]) / p["H"]),
        absolute_residual_error=float(abs(direct_e - e)),
        last_curvature_error=float(max_last_curvature_error),
        slope_equation_residual=float(abs(p["psi"])), correction_bound=float(B),
        direct_bounded_cost_reduction=float(bounded_gain), bounded_certificate=float(predicted_bounded),
        bounded_relative_error=float(abs(bounded_gain - predicted_bounded) / max(abs(predicted_bounded), mp.mpf("1e-70"))),
        curvature_asymptotic_ratio=float(p["H"] / (kappa * mp.mpf(str(distance)))))
    if result["relative_certificate_error"] > 1e-55 or result["bounded_relative_error"] > 1e-55:
        raise AssertionError("Independent original-cost verification disagrees with certificate")
    return result


def original_cost_stress():
    distances = [1e-1, 3e-2, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-8]
    errors = {"current": (.01, 0, 0), "later": (0, .01, 0),
              "law": (0, 0, .01), "mixed": (.01, .01, .01),
              "current_small": (.001, 0, 0), "current_large": (.1, 0, 0)}
    rows = []
    for name, error in errors.items():
        for distance in distances:
            row = stress_case(distance, *error, bound=.25)
            rows.append(dict(error_case=name, **row))
    write_csv("original_cost_critical_stress.csv", rows)
    fig, axes = plt.subplots(1, 2, figsize=(9.8, 3.25))
    ax = axes[0]
    for name, color, label in (("current", COLORS["shallow"], "Current coefficient error"),
                               ("later", COLORS["steep"], "Later coefficient error")):
        data = [r for r in rows if r["error_case"] == name]
        x = np.array([r["distance"] for r in data])
        ax.loglog(x, [r["certificate"] for r in data], color=color, lw=1.7, label=label)
        ax.loglog(x, [r["direct_cost_reduction"] for r in data], "o", color=color, ms=3.)
    ax.set_xlabel(r"Distance from critical retention, $\rho-\rho_c$")
    ax.set_ylabel("Unilateral cost reduction")
    ax.set_title("A  Direct costs reproduce the certificate")
    ax.legend(frameon=False, fontsize=8)
    ax.invert_xaxis()
    ax = axes[1]
    data = [r for r in rows if r["error_case"] == "current"]
    x = np.array([r["distance"] for r in data])
    ax.semilogx(x, [r["direct_bounded_cost_reduction"] for r in data], "o-",
                color=COLORS["bounded"], ms=3., lw=1.7, label=r"Correction limit $B=0.25$")
    ax.axhline(.25 * .01, ls=":", color=".5", label=r"Limit $B|\delta_0|$")
    ax.set_xlabel(r"Distance from critical retention, $\rho-\rho_c$")
    ax.set_ylabel("Restricted cost reduction")
    ax.set_title("B  A bounded unilateral correction")
    ax.invert_xaxis()
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, -3))
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(w_pad=2.7)
    for suffix in ("pdf", "png"):
        fig.savefig(FIGURES / ("forecast_critical_cost_checks." + suffix), dpi=180)
    plt.close(fig)
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repetitions", type=int, default=2000)
    parser.add_argument("--timing-repetitions", type=int, default=20)
    args = parser.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    allocation_check = check_integer_allocations()
    ranking = branch_comparison()
    stress = original_cost_stress()
    allocation, reference = allocation_experiment(args.repetitions)
    timings = timing_experiment(args.timing_repetitions)
    cpu_model = platform.processor()
    cpuinfo = Path('/proc/cpuinfo')
    if cpuinfo.exists():
        cpu_model = next((line.split(':', 1)[1].strip() for line in cpuinfo.read_text().splitlines()
                          if line.startswith('model name')), cpu_model)
    output = dict(seed=20261202, timing_seed=303151, integer_check_seed=1917,
        random_generator='NumPy Generator with PCG64',
        timing_environment=dict(python=sys.version.split()[0], platform=platform.platform(),
            machine=platform.machine(), processor=cpu_model, logical_cpus=os.cpu_count(),
            note='Single-process wall-clock measurements. Timings depend on hardware and concurrent workloads.'),
        ranking=ranking, allocation_reference=reference,
        integer_allocation_max_objective_discrepancy=allocation_check,
        stress_cases=len(stress), high_precision_decimal_digits=85,
        max_original_cost_certificate_relative_error=max(r["relative_certificate_error"] for r in stress),
        max_original_cost_curvature_relative_error=max(r["relative_curvature_error"] for r in stress),
        max_original_cost_residual_absolute_error=max(r["absolute_residual_error"] for r in stress),
        max_bounded_cost_relative_error=max(r["bounded_relative_error"] for r in stress),
        timing_summary=timings, elapsed_seconds=time.perf_counter() - started,
        scope="Constructed rank probabilities and execution parameters. Fixed rivals, inference centers and continuation rules. No market-data calibration.",
        repeated_trial_method="Independent binomial pilot and production counts have exactly the distribution of independent rank-indicator averages at the quadrature reference probabilities. Timing trials generate the full rank experiment.")
    (RESULTS / "forecast_experiment_verification.json").write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
