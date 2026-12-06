"""Exact independent audit of the noisy executed-order cost reduction.

Run from any working directory with ``python code/audit_noisy_costs.py``.
The report is written under the project root at
``results/noisy_execution/cost_audit.json``. Only SymPy and the standard
library are used. No production coefficient or equilibrium routine is imported.

The audit starts with the stage and compulsory-liquidation costs. It checks
the conditional continuation quadratic, the profiled first-order derivative,
the intended-order noise average, and the mean equations for arbitrary
symmetric cost coefficients. It does not replace the manuscript's probability,
integrability, or global-deviation arguments.
"""

from paths import OUTPUT_ROOT
import json

import sympy as S


def main():
    checks = {}
    half = S.Rational(1, 2)

    def check(name, expression, expected=0):
        residual = S.factor(expression - expected)
        if residual != 0:
            residual = S.simplify(residual)
        if residual != 0:
            raise AssertionError(f"{name}: nonzero residual {residual}")
        checks[name] = {"passed": True, "exact_residual": "0"}

    # Rival inventory w and final order v are unobserved. Their dependence in
    # the primitive cost must be jointly affine before conditional means can
    # be substituted. Own u and x are measurable at the private history.
    u, v, x, w, pressure, alpha1, rho = S.symbols(
        "u v x w pressure alpha1 rho", real=True
    )
    lam, eta1 = S.symbols("lambda eta1", positive=True)
    phi1, liquidation = S.symbols("phi1 L", nonnegative=True)
    stage1 = (
        eta1 * u**2 / 2
        + u * pressure
        + lam * u * (u + v) / 2
        + phi1 * (x + u) ** 2 / 2
        - alpha1 * (x + u)
    )
    terminal = (
        -(x + u) * rho * (pressure + lam * (u + v))
        + lam * (x + u) * (x + u + w + v) / 2
        + liquidation * (x + u) ** 2 / 2
    )
    primitive = stage1 + terminal
    impact = lam * (1 - rho)
    h_primitive = eta1 + phi1 + liquidation + 2 * impact
    d_primitive = phi1 + liquidation + impact
    linear_primitive = (
        d_primitive * x + lam * w / 2 + impact * v
        + (1 - rho) * pressure - alpha1
    )
    constant_linear = (
        lam * w / 2 + lam * (half - rho) * v - rho * pressure - alpha1
    )
    constant = (phi1 + liquidation + lam) * x**2 / 2 + constant_linear * x
    check("rival_inventory_affine", S.diff(primitive, w, 2))
    check("rival_order_affine", S.diff(primitive, v, 2))
    check("no_rival_inventory_order_product", S.diff(primitive, w, v))
    check(
        "primitive_continuation_quadratic",
        primitive,
        h_primitive * u**2 / 2 + linear_primitive * u + constant,
    )
    check("primitive_continuation_curvature", S.diff(primitive, u, 2), h_primitive)
    check(
        "continuation_completed_square",
        primitive,
        h_primitive * (u + linear_primitive / h_primitive) ** 2 / 2
        + constant - linear_primitive**2 / (2 * h_primitive),
    )

    # Solve the two conditional-mean continuation equations independently.
    h = S.symbols("h", positive=True)
    d, c, b_ret = S.symbols("d c b_ret", real=True)
    k = -(h * d - c * lam / 2) / (h**2 - c**2)
    ell = -(h * lam / 2 - c * d) / (h**2 - c**2)
    g = -b_ret / (h + c)
    beta = 1 / (h + c)
    check("mean_continuation_own_holding", h * k + c * ell, -d)
    check("mean_continuation_rival_holding", h * ell + c * k, -lam / 2)
    check("mean_continuation_pressure", (h + c) * g, -b_ret)
    check("mean_continuation_return", (h + c) * beta, 1)
    actual_minus_inferred = S.symbols("actual_minus_inferred", real=True)
    check(
        "actual_holding_best_response_adjustment",
        h * (-d * actual_minus_inferred / h) + d * actual_minus_inferred,
    )

    # For the initial reduction, leave the already verified continuation
    # coefficients abstract. This makes the audit valid for all symmetric costs.
    k, ell, g, beta, posterior_gain = S.symbols("k ell g beta K", real=True)
    q0, eta0, theta, a, aj, xbarj, mi, ci, cj, mj, alpha0 = S.symbols(
        "Q0 eta0 theta a aj xbarj mi ci cj mj alpha0", real=True
    )
    impact_substitution = {c: lam * (1 - rho)}
    xi = theta + a
    xbari = mi + posterior_gain * (a - ci) + a
    pressure = rho * lam * (a + aj)
    rival_mean = k * xbarj + ell * xbari + g * pressure + beta * alpha1
    linear = d * xi + lam * xbarj / 2 + c * rival_mean + (1 - rho) * pressure - alpha1
    bbar = lam * xbarj / 2 + lam * (half - rho) * rival_mean - rho * pressure - alpha1
    profiled = (
        (eta0 + lam) * a**2 / 2 + lam * a * aj / 2 - alpha0 * xi
        + q0 * xi**2 / 2 + bbar * xi - linear**2 / (2 * h)
    )
    response = ell * (1 + posterior_gain) + g * rho * lam
    f = lam * (half - rho) * response - lam * rho**2
    tau = (d + c * (response + rho)) / h
    A = q0 + f - tau * d
    H = eta0 + lam + q0 + 2 * f - h * tau**2
    C = lam * (half - rho) - tau * c
    D = -rho - tau * (1 - rho)
    P = A + C * ell
    Q = lam * (1 - tau) / 2 + C * k
    Rm = rho * lam * (D + C * g)
    F = tau - 1 + C * beta
    check("rival_response_derivative", S.diff(rival_mean, a), response)
    check("profile_constant_linear_derivative", S.diff(bbar, a), f)
    check(
        "continuation_linear_derivative",
        (S.diff(linear, a) - h * tau).subs(impact_substitution),
    )
    expected_gradient = (
        H * a + A * theta + (lam / 2 + Rm) * aj + Q * xbarj
        + C * ell * (mi - posterior_gain * ci) + F * alpha1 - alpha0
    )
    check(
        "profiled_initial_gradient",
        (S.diff(profiled, a) - expected_gradient).subs(impact_substitution),
    )
    check(
        "profiled_initial_curvature",
        (S.diff(profiled, a, 2) - H).subs(impact_substitution),
    )
    check("profiled_initial_is_quadratic", S.diff(profiled, a, 3))
    check(
        "mean_coefficient_identity",
        (H - C * ell * posterior_gain - eta0 - lam - P - Rm).subs(impact_substitution),
    )

    # Average the executed-order quadratic using only E[Z]=0 and E[Z²]=sigma_z².
    # No Gaussian property is needed for this particular averaging step.
    b, z = S.symbols("b z", real=True)
    variance_z = S.symbols("sigma_z_squared", nonnegative=True)
    shifted = S.Poly(S.expand(profiled.subs(a, b + z)), z)
    noise_average = shifted.nth(0) + shifted.nth(2) * variance_z
    check(
        "intended_order_execution_noise_average",
        (noise_average - profiled.subs(a, b) - H * variance_z / 2).subs(impact_substitution),
    )

    # The remaining expectation is affine in the rival's executed order,
    # inferred holding, and later public return. Its mean substitutions are exact.
    abar1, slope = S.symbols("alpha1_bar s", real=True)
    initial_derivative = expected_gradient.subs(
        {a: b, aj: cj, xbarj: mj + cj, alpha1: abar1}
    )
    equilibrium_derivative = initial_derivative.subs(b, ci + slope * (theta - mi))
    mean_equation_residual = (
        (eta0 + lam + P + Rm) * ci + (lam / 2 + Q + Rm) * cj
        + P * mi + Q * mj + F * abar1 - alpha0
    )
    check(
        "slope_and_mean_equations",
        (
            equilibrium_derivative
            - (slope * H + A) * (theta - mi) - mean_equation_residual
        ).subs(impact_substitution),
    )
    diagonal = eta0 + lam + P + Rm
    off_diagonal = lam / 2 + Q + Rm
    check("mean_system_plus_eigenvalue", diagonal + off_diagonal, eta0 + 3 * lam / 2 + P + Q + 2 * Rm)
    check("mean_system_minus_eigenvalue", diagonal - off_diagonal, eta0 + lam / 2 + P - Q)

    # Gaussian conditioning is independent of the strategic cost reduction.
    variance_theta, epsilon = S.symbols("sigma_theta_squared epsilon", positive=True)
    covariance = slope * variance_theta
    order_variance = (slope**2 + epsilon) * variance_theta
    check("gaussian_posterior_gain", covariance / order_variance, slope / (slope**2 + epsilon))
    check(
        "gaussian_posterior_variance",
        variance_theta - covariance**2 / order_variance,
        variance_theta * epsilon / (slope**2 + epsilon),
    )

    root = OUTPUT_ROOT
    output = root / "results" / "noisy_execution" / "cost_audit.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    report = {
        "status": "passed",
        "scope": "arbitrary symmetric cost coefficients",
        "method": "independent exact symbolic expansion from stage and liquidation costs",
        "production_imports": False,
        "sympy_version": S.__version__,
        "check_count": len(checks),
        "checks": checks,
        "limitations": [
            "Conditional expectation, Bayes consistency, integrability, and admissible deviations are justified in the manuscript.",
            "These identities do not classify stationary roots or establish branch signs.",
        ],
    }
    output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "check_count": len(checks), "output": str(output.relative_to(root))}))


if __name__ == "__main__":
    main()
