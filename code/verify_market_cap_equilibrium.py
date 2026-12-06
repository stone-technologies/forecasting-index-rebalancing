"""Verify the market-cap prior integration using independent calculations.

All inputs below are constructed verification cases. No market paths, empirical
calibration factors, or archived predictions are read or changed. Direct-cost
verification evaluates the original stage and liquidation objective, recovers
quadratics from function values, and only then compares the loss certificate.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from paths import OUTPUT_ROOT

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import ndtr
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
SOURCE = HERE
sys.path.insert(0, str(SOURCE))
from region_coefficients import coefficients, normalized_polynomial, normalized_slopes
from forecast_experiments import original_cost


def normal_probability(gap, drift, sigma, horizon):
    return float(ndtr((gap + drift * horizon) / (sigma * math.sqrt(horizon))))


def verify_closure():
    cases = []
    for sessions in (5, 20, 60):
        horizon = sessions / 252
        elapsed = 0.4 * horizon
        sigma = 0.3
        for gap in (-0.1, 0.0, 0.1):
            for drift in (0.0, 0.07):
                p0 = normal_probability(gap, drift, sigma, horizon)

                def integrand(z):
                    next_gap = gap + drift * elapsed + sigma * math.sqrt(elapsed) * z
                    p1 = normal_probability(next_gap, drift, sigma, horizon - elapsed)
                    return p1 * math.exp(-z * z / 2) / math.sqrt(2 * math.pi)

                mean_p1, quadrature_error = quad(integrand, -np.inf, np.inf,
                                               epsabs=2e-13, epsrel=2e-13)
                displacement, g0, g1 = 1.7, 0.2, 0.85
                expected_increment = displacement * (g1 * mean_p1 - g0 * p0)
                asserted_increment = displacement * (g1 - g0) * p0
                assert abs(mean_p1 - p0) < 2e-12
                assert abs(expected_increment - asserted_increment) < 2e-12
                cases.append(dict(sessions=sessions, gap=gap, drift=drift,
                    posterior_closure_error=abs(mean_p1 - p0),
                    benchmark_increment_error=abs(expected_increment - asserted_increment),
                    quadrature_reported_error=quadrature_error))
    return cases


def verify_modulus():
    rows = []
    for shift in (0.0, 0.001, 0.1, 1.0, 5.0, 20.0):
        predicted = 2 * ndtr(shift / 2) - 1
        if shift:
            optimum = minimize_scalar(lambda z: -(ndtr(z + shift) - ndtr(z)),
                bounds=(-shift - 8, 8), method="bounded",
                options={"xatol": 1e-12})
            numerical = -float(optimum.fun)
        else:
            numerical = 0.0
        attained = ndtr(shift / 2) - ndtr(-shift / 2)
        assert abs(numerical - predicted) < 3e-13
        assert abs(attained - predicted) < 3e-16
        rows.append(dict(standardized_gap_error=shift, exact_modulus=float(predicted),
                         optimized_modulus=numerical, error=abs(numerical - predicted)))
    return rows


def mp_slope(rho, branch):
    a2, a1, a0 = normalized_polynomial(rho)
    steep = (-a1 - mp.sqrt(a1 * a1 - 4 * a2 * a0)) / (2 * a2)
    return steep if branch == "steep" else a0 / (a2 * steep)


def verify_original_cost(branch, rho_text):
    mp.mp.dps = 85
    rho = mp.mpf(rho_text)
    par = coefficients(rho, mp_slope(rho, branch))
    gap = mp.mpf("-.015")
    gap_error = mp.mpf(".012")
    sigma, horizon = mp.mpf(".3"), mp.mpf(20) / 252
    cdf = lambda d: (1 + mp.erf(d / (sigma * mp.sqrt(2 * horizon)))) / 2
    actual_p, approximate_p = cdf(gap), cdf(gap + gap_error)
    q0, q1, bound = mp.mpf(".6"), mp.mpf(".4"), mp.mpf(".08")
    inventory_means = (mp.mpf(".3"), mp.mpf("-.2"))
    theta, inventory_sd = mp.mpf(".4"), mp.mpf(".7")
    matrix = mp.matrix([[par["mean_diag"], par["mean_off"]],
                        [par["mean_off"], par["mean_diag"]]])

    def centers(probability):
        rhs = mp.matrix([q0 * probability - par["F"] * q1 * probability
                         - par["P"] * inventory_means[i]
                         - par["Q"] * inventory_means[1-i] for i in range(2)])
        return mp.lu_solve(matrix, rhs)

    approximate_centers = centers(approximate_p)
    actual_centers = centers(actual_p)
    mean_shift = (q0 - par["F"] * q1) * (actual_p - approximate_p) / par["Mplus"]
    mean_error = max(abs(actual_centers[i] - approximate_centers[i] - mean_shift)
                     for i in range(2))
    assert mean_error < mp.mpf("1e-75")
    initial = approximate_centers[0] + par["s"] * (theta - inventory_means[0])
    alpha0 = q0 * actual_p

    def total_cost(own_a):
        total = mp.mpf(0)
        for rival_theta in (inventory_means[1] - inventory_sd,
                            inventory_means[1] + inventory_sd):
            rival_a = approximate_centers[1] + par["s"] * (rival_theta - inventory_means[1])
            own_inferred = inventory_means[0] + (own_a - approximate_centers[0]) / par["s"] + own_a
            rival_x = rival_theta + rival_a
            pressure = rho * (own_a + rival_a)
            for indicator, probability in ((0, 1 - actual_p), (1, actual_p)):
                alpha1 = q1 * indicator
                rival_u = (par["k"] * rival_x + par["ell"] * own_inferred
                           + par["g"] * pressure + par["beta"] * alpha1)

                def cost(last_order):
                    return original_cost(par, theta, rival_theta, own_a, rival_a,
                                         last_order, rival_u, alpha0, alpha1)

                zero, plus, minus = cost(0), cost(1), cost(-1)
                curvature = plus + minus - 2 * zero
                gradient = (plus - minus) / 2
                last_best = -gradient / curvature
                total += probability * cost(last_best) / 2
        return total

    center, plus, minus = total_cost(initial), total_cost(initial + 1), total_cost(initial - 1)
    direct_H = plus + minus - 2 * center
    direct_e = (plus - minus) / 2
    direct_best = initial - direct_e / direct_H
    direct_gain = center - total_cost(direct_best)
    loading = par["F"] * q1 - q0
    residual = loading * (actual_p - approximate_p)
    asserted_gain = residual * residual / (2 * par["H"])
    correction = max(-bound, min(bound, -direct_e / direct_H))
    bounded_gain = center - total_cost(initial + correction)
    asserted_bounded = (residual * residual / (2 * par["H"])
        if abs(residual) <= bound * par["H"]
        else bound * abs(residual) - par["H"] * bound * bound / 2)
    relative_gain_error = abs(direct_gain - asserted_gain) / asserted_gain
    relative_bounded_error = abs(bounded_gain - asserted_bounded) / asserted_bounded
    assert par["H"] > 0
    assert abs(direct_H - par["H"]) < mp.mpf("1e-70")
    assert abs(direct_e - residual) < mp.mpf("1e-70")
    assert relative_gain_error < mp.mpf("1e-60")
    assert relative_bounded_error < mp.mpf("1e-60")
    return dict(branch=branch, rho=float(rho), actual_probability=float(actual_p),
        approximate_probability=float(approximate_p), curvature=float(par["H"]),
        probability_loading=float(loading), mean_response_error=float(mean_error),
        direct_cost_gain=float(direct_gain), asserted_gain=float(asserted_gain),
        relative_gain_error=float(relative_gain_error),
        direct_bounded_gain=float(bounded_gain), asserted_bounded_gain=float(asserted_bounded),
        relative_bounded_error=float(relative_bounded_error))


def gain_bounded(residual, curvature, bound):
    magnitude = np.abs(residual)
    return np.where(magnitude <= curvature * bound,
                    residual * residual / (2 * curvature),
                    bound * magnitude - curvature * bound * bound / 2)


def verify_rates():
    p, q0, q1, bound = 0.37, 0.6, 0.4, 0.05
    fixed = coefficients(1.0, normalized_slopes(1.0)[1])
    fixed_loading = fixed["F"] * q1 - q0
    fixed_constant = fixed_loading**2 * p * (1 - p) / (2 * fixed["H"])
    critical = 2 - mp.sqrt(2)
    critical_loading = -math.sqrt(2) * q1 / 12 - q0
    critical_constant = bound * abs(critical_loading) * math.sqrt(2 * p * (1 - p) / math.pi)
    rows = []
    for n in (64, 256, 1024, 4096, 16384, 65536):
        errors = p - np.arange(n + 1) / n
        probabilities = binom.pmf(np.arange(n + 1), n, p)
        fixed_loss = float(np.dot(probabilities, gain_bounded(fixed_loading * errors, fixed["H"], bound)))
        rho = critical + mp.mpf(".2") / n**2
        near = coefficients(rho, mp_slope(rho, "shallow"))
        near_loading = float(near["F"]) * q1 - q0
        near_loss = float(np.dot(probabilities, gain_bounded(near_loading * errors, float(near["H"]), bound)))
        rows.append(dict(n=n, fixed_n_times_loss=n * fixed_loss,
            fixed_asymptotic_constant=fixed_constant,
            near_sqrt_n_times_loss=math.sqrt(n) * near_loss,
            near_asymptotic_constant=critical_constant,
            near_curvature=float(near["H"])))
    assert abs(rows[-1]["fixed_n_times_loss"] / fixed_constant - 1) < 1e-10
    assert abs(rows[-1]["near_sqrt_n_times_loss"] / critical_constant - 1) < 5e-5
    return rows


def main():
    direct_cases = [("steep", "1"), ("shallow", "1"), ("shallow", ".6")]
    mp.mp.dps = 85
    direct_cases.append(("shallow", mp.nstr(2 - mp.sqrt(2) + mp.mpf("1e-7"), 80)))
    results = dict(status="passed", all_inputs_constructed=True,
        posterior_closure=verify_closure(), probability_modulus=verify_modulus(),
        original_cost_verification=[verify_original_cost(branch, rho) for branch, rho in direct_cases],
        sampling_rates=verify_rates())
    path = OUTPUT_ROOT / "results" / "market_cap_prior" / "equilibrium_verification.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    summary = dict(status=results["status"],
        closure_max_error=max(r["posterior_closure_error"] for r in results["posterior_closure"]),
        modulus_max_error=max(r["error"] for r in results["probability_modulus"]),
        direct_cost_max_relative_error=max(r["relative_gain_error"] for r in results["original_cost_verification"]),
        bounded_cost_max_relative_error=max(r["relative_bounded_error"] for r in results["original_cost_verification"]),
        verification_output=str(path))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
