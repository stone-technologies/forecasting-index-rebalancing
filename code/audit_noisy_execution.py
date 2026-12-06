"""Independent exact audit of the Gaussian execution-noise boundary.

Uses only the primitive coefficient definitions. No production coefficient
or root routine is imported.
"""
from paths import OUTPUT_ROOT
import json
import sympy as S


def main():
    rho, K, slope, eps = S.symbols("rho K slope eps", real=True)
    c = 1 - rho
    h = 5 - 2 * rho
    d = 3 - rho
    half = S.Rational(1, 2)
    k = -(h * d - c * half) / (h**2 - c**2)
    ell = -(h * half - c * d) / (h**2 - c**2)
    g = -c / (h + c)
    beta = 1 / (h + c)
    response = ell * (1 + K) + g * rho
    f = (half - rho) * response - rho**2
    tau = (d + c * (response + rho)) / h
    A = S.factor(3 + f - tau * d)
    H = S.factor(5 + 2 * f - h * tau**2)
    C = half - rho - tau * c
    D = -rho - tau * c
    P = A + C * ell
    Q = (1 - tau) / 2 + C * k
    Rm = rho * (D + C * g)
    F = tau - 1 + C * beta
    Mp = S.factor(S.Rational(5, 2) + P + Q + 2 * Rm)
    Mm = S.factor(S.Rational(3, 2) + P - Q)
    sc = (163 - 116 * S.sqrt(2)) / 49
    rc = 2 - S.sqrt(2)
    ec = sc**2 / 4
    critical = {K: 1 / sc, rho: rc}
    checks = {}
    exact = {}

    def check(name, expression, expected=0):
        residue = S.simplify(expression - expected)
        if residue != 0:
            raise AssertionError((name, residue))
        checks[name] = True

    def record(name, value):
        exact[name] = {
            "exact": str(S.simplify(value)),
            "numeric": float(S.N(value, 18)),
        }

    for name, value in [
        ("critical_slope", sc), ("critical_retention", rc),
        ("critical_posterior_coefficient", 1 / sc),
        ("epsilon_star", ec), ("sigma_ratio_max", -sc / 2),
    ]:
        record(name, value)

    for name, expr, expected in [
        ("A_critical", A, 0), ("H_critical", H, 0),
        ("tau_critical", tau, 1), ("F_critical", F, -S.sqrt(2) / 12),
        ("Mplus_critical", Mp, (35 * S.sqrt(2) - 8) / 24),
        ("Mminus_critical", Mm, (14 - 3 * S.sqrt(2)) / 8),
    ]:
        value = S.simplify(expr.subs(critical))
        check(name, value, expected)
        record(name, value)

    # Differentiate in the intended slope after imposing Bayesian updating.
    Anoise = A.subs(K, slope / (slope**2 + eps))
    Hnoise = H.subs(K, slope / (slope**2 + eps))
    Psi = slope * Hnoise + Anoise
    point = {slope: sc, rho: rc, eps: 0}
    jac = S.Matrix([
        [S.diff(Psi, slope), S.diff(Psi, rho)],
        [S.diff(Hnoise, slope), S.diff(Hnoise, rho)],
    ]).subs(point).applyfunc(S.simplify)
    expected_jac = S.Matrix([
        [-(3781 + 2655 * S.sqrt(2)) / 168, (177 - 438 * S.sqrt(2)) / 98],
        [-(5787 + 4091 * S.sqrt(2)) / 84, -5 - 4 * S.sqrt(2)],
    ])
    for i in range(2):
        for j in range(2):
            check(f"jacobian_{i}_{j}", jac[i, j], expected_jac[i, j])
            record(f"jacobian_{i}_{j}", jac[i, j])
    determinant = S.simplify(jac.det())
    check("jacobian_determinant", determinant, -(1511 + 1069 * S.sqrt(2)) / 21)
    record("jacobian_determinant", determinant)
    kappa0 = S.simplify(determinant / jac[0, 0])
    check("kappa_zero", kappa0, (856 + 704 * S.sqrt(2)) / 577)
    record("kappa_zero", kappa0)
    assert float(kappa0) > 0
    checks["positive_zero_noise_curvature_derivative"] = True

    # Critical noisy locus: exact equality follows from s²-sc*s+eps=0.
    sp = S.symbols("critical_noisy_slope", nonzero=True, real=True)
    check("critical_noisy_coefficient", sp / (sp**2 + (sc * sp - sp**2)), 1 / sc)

    # Eliminate K at A=0, preserving its exceptional rho.
    Ka = S.factor(S.solve(A, K)[0])
    Ka_expected = -(
        (2 * rho - 5)**2 * (2 * rho**3 - 6 * rho**2 - 10 * rho + 23)
        / ((2 * rho**2 - 6 * rho + 1) * (2 * rho**2 - 4 * rho - 1))
    )
    check("A_zero_posterior_coefficient", Ka, Ka_expected)
    Ha = S.factor(H.subs(K, Ka))
    Ha_expected = -(
        (rho**2 - 4 * rho + 2) * (2 * rho**3 - 3 * rho**2 - 10 * rho + 14)
        / (2 * rho**2 - 4 * rho - 1)**2
    )
    check("zero_curvature_elimination", Ha, Ha_expected)
    r0 = (3 - S.sqrt(7)) / 2
    A0 = S.simplify(A.subs(rho, r0))
    check("exceptional_point", A0, (13 + 11 * S.sqrt(7)) / 36)
    record("A_at_exceptional_point", A0)
    assert float(A0) > 0
    checks["exceptional_point_excluded"] = True
    cubic = 2 * rho**3 - 3 * rho**2 - 10 * rho + 14
    check("cubic_derivative", S.diff(cubic, rho), 6 * rho * (rho - 1) - 10)
    check("cubic_at_one", cubic.subs(rho, 1), 3)
    # The derivative is <= -10 on [0,1], and the minimum cubic value is 3.
    checks["cubic_positive_on_unit_interval"] = True

    # Independent steep-root continuation margins.
    steep = (-317 + 202 * S.sqrt(2)) / 79
    steep_point = {slope: steep, rho: rc, eps: 0}
    check("steep_stationarity", Psi.subs(steep_point))
    record("steep_slope_at_critical_retention", steep)
    steep_values = [
        ("steep_Psi_s", S.diff(Psi, slope).subs(steep_point)),
        ("steep_H", Hnoise.subs(steep_point)),
        ("steep_Mplus", Mp.subs({K: 1 / steep, rho: rc})),
        ("steep_Mminus", Mm.subs({K: 1 / steep, rho: rc})),
    ]
    for name, val in steep_values:
        val = S.simplify(val)
        record(name, val)
        assert float(val) > 0
        checks[name + "_positive"] = True

    partials = {}
    for name, expr in [
        ("A_K", S.diff(A, K)), ("H_K", S.diff(H, K)),
        ("A_rho", S.diff(A, rho)), ("H_rho", S.diff(H, rho)),
    ]:
        partials[name] = S.simplify(expr.subs(critical))
        record(name, partials[name])
    n = partials["H_rho"] * partials["A_K"] - partials["H_K"] * partials["A_rho"]
    checkpoints = []
    for ratio in [S.Rational(0), S.Rational(2, 100), S.Rational(1, 10)]:
        noisy_s = (sc - S.sqrt(sc**2 - 4 * ec * ratio)) / 2
        vpost = S.simplify(ec * ratio / (noisy_s**2 + ec * ratio))
        kp = S.simplify(n / (partials["A_K"] + noisy_s * partials["H_K"]))
        check("posterior_variance_ratio_" + str(ratio), vpost, (1 - S.sqrt(1 - ratio)) / 2)
        checkpoints.append({
            "epsilon_over_epsilon_star": float(ratio),
            "critical_slope": float(S.N(noisy_s, 18)),
            "posterior_variance_fraction": float(S.N(vpost, 18)),
            "curvature_derivative": float(S.N(kp, 18)),
        })

    output = {
        "status": "pass", "number_of_exact_or_sign_checks": len(checks),
        "checks": checks, "constants": exact,
        "critical_noise_checkpoints": checkpoints,
        "scope": "Reference costs, common-slope Gaussian executed-order family. Local strict-branch result only.",
        "minor_correction": "Use the absolute posterior-coefficient bound for the negative critical coefficient.",
    }
    target = OUTPUT_ROOT / "results" / "noisy_execution" / "independent_audit.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(output, indent=2) + "\n")
    print(json.dumps({"status": output["status"], "checks": len(checks), "output": str(target)}, indent=2))


if __name__ == "__main__":
    main()
