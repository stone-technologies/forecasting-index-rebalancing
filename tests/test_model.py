"""Numerical checks against primitive costs and independent finite problems."""
from pathlib import Path
import math
import sys
import unittest

import mpmath as mp
import numpy as np
from scipy.stats import binom

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))

import bounded_corrections as bounded
import forecast_experiments as experiments
import market_cap_prior as prior
import noisy_execution as noisy
from region_coefficients import coefficients, normalized_slopes


class BranchTests(unittest.TestCase):
    def test_full_retention_exact_roots(self):
        expected = [(-11 - math.sqrt(33)) / 44, (-11 + math.sqrt(33)) / 44]
        np.testing.assert_allclose(normalized_slopes(1), expected, rtol=1e-14)
        for slope in expected:
            profile = coefficients(1, slope)
            self.assertAlmostEqual(profile["psi"], 0, places=12)
            self.assertGreater(profile["H"], 0)
            self.assertGreater(min(profile["Mplus"], profile["Mminus"]), 0)

    def test_stationary_root_requires_curvature_and_separation(self):
        for rho in np.linspace(0, 1, 31):
            steep = coefficients(rho, normalized_slopes(rho)[0])
            self.assertGreater(steep["H"], 0)
            self.assertGreater(min(steep["Mplus"], steep["Mminus"]), 0)
        for rho in [0.1, 0.3, 0.5]:
            shallow = coefficients(rho, normalized_slopes(rho)[1])
            self.assertAlmostEqual(shallow["psi"], 0, places=10)
            self.assertLess(shallow["H"], 0)
        for rho in [0.6, 0.8, 1.0]:
            shallow = coefficients(rho, normalized_slopes(rho)[1])
            self.assertGreater(shallow["H"], 0)
            self.assertGreater(min(shallow["Mplus"], shallow["Mminus"]), 0)
        excluded = (3 - math.sqrt(7)) / 2
        self.assertLess(abs(normalized_slopes(excluded)[1]), 1e-15)
        with self.assertRaises(ValueError):
            coefficients(excluded, 0)

    def test_certificate_from_independent_primitive_cost_values(self):
        for distance in [0.01, 1e-7]:
            result = experiments.stress_case(distance, 0.01, -0.02, 0.03, 0.25)
            self.assertLess(result["relative_certificate_error"], 1e-55)
            self.assertLess(result["bounded_relative_error"], 1e-55)
            self.assertLess(result["absolute_residual_error"], 1e-55)
            self.assertGreater(result["direct_cost_reduction"], 0)


class AllocationTests(unittest.TestCase):
    def test_integer_quadratic_allocation_matches_exhaustive_search(self):
        weights = np.array([0.03, 2.0, 0.7])
        budget = 13
        counts = experiments.integer_allocations(weights, budget)
        brute = min(np.sum(weights / n) for n in bounded.compositions(budget, len(weights)))
        self.assertEqual(int(counts.sum()), budget)
        self.assertGreaterEqual(int(counts.min()), 1)
        self.assertAlmostEqual(float(np.sum(weights / counts)), float(brute), places=13)
        with self.assertRaises(ValueError):
            experiments.integer_allocations(weights, 2)
        with self.assertRaises(ValueError):
            experiments.integer_allocations([0, 1], 10)

    def test_bounded_oracle_and_envelope_allocations(self):
        probabilities = np.array([0.1, 0.35, 0.6])
        multipliers = np.array([0.3, 0.8, 0.5])
        budget = 14
        table = np.full((3, budget + 1), np.nan)
        for j, p in enumerate(probabilities):
            for n in range(1, budget + 1):
                k = np.arange(n + 1)
                table[j, n] = multipliers[j] * np.dot(binom.pmf(k, n, p), abs(k / n - p))
        counts, value = bounded.integer_finite_risk_oracle(table, budget)
        candidates = list(bounded.compositions(budget, 3))
        brute = min(table[np.arange(3), n].sum() for n in candidates)
        self.assertEqual(int(counts.sum()), budget)
        self.assertAlmostEqual(value, float(brute), places=14)
        weights = multipliers * np.sqrt(probabilities * (1 - probabilities))
        envelope_counts = bounded.integer_bound_allocation(weights, budget)
        envelope = np.sum(weights / np.sqrt(envelope_counts))
        brute_envelope = min(np.sum(weights / np.sqrt(n)) for n in candidates)
        self.assertAlmostEqual(float(envelope), float(brute_envelope), places=14)

    def test_conditional_rank_quadrature(self):
        gaps = np.array([-1.2, -0.75, -0.3, 0.15, 0.6, 1.05])
        p128 = experiments.rank_probability(gaps, 128)
        p256 = experiments.rank_probability(gaps, 256)
        np.testing.assert_allclose(p128, p256, atol=1e-10, rtol=0)
        self.assertTrue(np.all(np.diff(p256) > 0))
        self.assertTrue(np.all((p256 > 0) & (p256 < 1)))

    def test_bounded_gain_and_exact_binomial_identity(self):
        errors = np.array([-1.0, -0.01, 0.0, 0.03, 2.0])
        cap, curvature = 0.25, 0.04
        gain = bounded.bounded_gain(errors, curvature, cap)
        for error, actual in zip(errors, gain):
            shifts = [-cap, cap, max(-cap, min(cap, -error / curvature))]
            direct = max(-error * shift - curvature * shift**2 / 2 for shift in shifts)
            self.assertAlmostEqual(float(actual), float(direct), places=14)
        np.testing.assert_allclose(bounded.bounded_gain(errors, 0, cap), cap * abs(errors))
        for n in [1, 17, 128]:
            p = 0.35
            k = np.arange(n + 1)
            direct = np.dot(binom.pmf(k, n, p), abs(k / n - p))
            self.assertAlmostEqual(float(direct), bounded.binomial_absolute_error(n, p), places=14)


class ProbabilityTests(unittest.TestCase):
    def test_probability_boundary_and_sharp_modulus(self):
        np.testing.assert_array_equal(prior.inclusion_probability([-0.01, 0, 0.01], 0), [0, 1, 1])
        self.assertAlmostEqual(float(prior.inclusion_probability(0, 20)), 0.5)
        error = 0.02
        attained = prior.inclusion_probability(error / 2, 20) - prior.inclusion_probability(-error / 2, 20)
        self.assertAlmostEqual(float(attained), float(prior.sharp_gap_error(error, 20)), places=14)
        self.assertTrue(prior.verify()["all_checks_pass"])

    def test_noiseless_posterior_reproduces_exact_inference(self):
        for rho in [0.6, 0.9, 1.0]:
            for slope in normalized_slopes(rho):
                direct = coefficients(rho, slope)
                recovered = noisy.coefficients(rho, slope, 0)
                self.assertAlmostEqual(float(recovered["K"]), 1 / slope, places=12)
                self.assertEqual(recovered["posterior_fraction"], 0)
                for key in ["H", "A", "tau", "F", "Mplus", "Mminus"]:
                    self.assertAlmostEqual(float(recovered[key]), direct[key], places=12)

    def test_noisy_slope_and_posterior_are_solved_jointly(self):
        with mp.workdps(65):
            epsilon = mp.mpf("0.1") * noisy.EPS_STAR
            initial = noisy.critical_slope(epsilon)
            critical = noisy.coefficients(noisy.RHO_C, initial, epsilon)
            self.assertLess(abs(critical["K"] - 1 / noisy.S_C), mp.mpf("1e-55"))
            expected_variance = (1 - mp.sqrt(mp.mpf("0.9"))) / 2
            self.assertLess(abs(critical["posterior_fraction"] - expected_variance), mp.mpf("1e-55"))
            rho = noisy.RHO_C + mp.mpf("0.0001")
            slope = noisy.slope_at(rho, epsilon, initial)
            point = noisy.coefficients(rho, slope, epsilon)
            self.assertLess(abs(point["psi"]), mp.mpf("1e-50"))
            self.assertGreater(point["H"], 0)
            self.assertGreater(min(point["Mplus"], point["Mminus"]), 0)
            self.assertLess(noisy.mean_orders(point)[1], mp.mpf("1e-50"))
            self.assertGreater(abs(noisy.coefficients(rho, initial, epsilon)["psi"]), mp.mpf("1e-8"))


if __name__ == "__main__":
    unittest.main()
