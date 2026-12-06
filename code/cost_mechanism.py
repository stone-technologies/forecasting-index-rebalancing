#!/usr/bin/env python3
"""Verify the cost mechanism and draw scale-free correction diagnostics.

The figure conditions on prescribed separating assessments. The correction cap
is unilateral. No bounded-action or noisy-observation equilibrium is computed.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import sympy as sy


from paths import OUTPUT_ROOT as BASE
OUT = BASE / "results" / "mechanism"
FIG = BASE / "figures"


def exact_checks():
    rho, eta0, eta1, v, phi0, lam, response, z, tau, scale = sy.symbols(
        "rho eta0 eta1 v phi0 lam response z tau scale", real=True
    )
    b = 1 - rho
    c = lam * b
    h = eta1 + v + 2 * c
    d = v + c
    q0 = phi0 + v + lam
    f = lam * (sy.Rational(1, 2) - rho) * response - lam * rho**2
    tt = (d + c * (response + rho)) / h
    aa = q0 + f - tt * d
    hh = eta0 + lam + q0 + 2 * f - h * tt**2
    checks = {}

    def check(name, value):
        ok = sy.cancel(value) == 0
        checks[name] = ok
        if not ok:
            raise ArithmeticError(f"Failed exact identity {name}: {value}")

    check("feedback_decomposition", hh.subs(response, response + z) - hh
          - 2 * (lam * (sy.Rational(1, 2) - rho) - c * tt) * z
          + c**2 * z**2 / h)
    check("feedback_derivative", sy.diff(hh.subs(response, response + z), z)
          - 2 * (lam * (sy.Rational(1, 2) - rho) - c * tt)
          + 2 * c**2 * z / h)
    check("critical_elimination", hh - 2 * aa
          + h * tt**2 - 2 * d * tt + v + phi0 - eta0)
    aa_tau = aa.subs(response, (h * tau - d) / c - rho)
    aux_a = 2 * b * phi0 + lam * (1 - rho**2)
    aux_b = (2 * rho - 1) * eta1 + 2 * lam * b * rho
    check("critical_type_identity", 2 * b * aa_tau
          - (v + aux_a - tau * (v + aux_b)))
    critical_polynomial = (h * (v + aux_a)**2
                          - 2 * d * (v + aux_a) * (v + aux_b)
                          + (v + phi0 - eta0) * (v + aux_b)**2)
    check("balanced_tau_one", (h - 2 * d + v + phi0 - eta0)
          .subs(eta0, eta1 + phi0))
    balance_equation = 2 * b * phi0 + lam * b**2 - (2 * rho - 1) * eta1
    check("balanced_retention_equation", aux_a - aux_b - balance_equation)
    formal_eta0 = eta1 + phi0
    root = 1 + formal_eta0 / lam - sy.sqrt(formal_eta0**2 + lam * eta1) / lam
    check("balanced_threshold_root", balance_equation.subs(rho, root))
    rr = (h * tau - d) / c - rho
    ell = -(h * lam / 2 - c * d) / (h**2 - c**2)
    g = -b / (h + c)
    inverse_s = (rr - ell - g * rho * lam) / ell
    check("slope_reconstruction", ell * (1 + inverse_s) + g * rho * lam - rr)

    fixed = {eta0: 1, eta1: 1, phi0: 0, lam: 1,
             rho: 2 - sy.sqrt(2)}
    derivative = sy.simplify(-sy.diff(critical_polynomial, phi0).subs(fixed)
                            / sy.diff(critical_polynomial, rho).subs(fixed))
    check("transverse_penalty_derivative", derivative - (v + 3) / 8)
    check("mixed_terminal_penalty_derivative", sy.diff(derivative, v)
          - sy.Rational(1, 8))
    simultaneous_scale = {eta0: eta0 / scale, eta1: eta1 / scale,
                          v: v / scale, phi0: phi0 / scale, lam: lam / scale}
    check("quantity_scale_curvature", hh.subs(simultaneous_scale, simultaneous=True)
          - hh / scale)
    check("quantity_scale_type_coefficient",
          aa.subs(simultaneous_scale, simultaneous=True) - aa / scale)
    check("quantity_scale_feedback", ell.subs(simultaneous_scale, simultaneous=True) - ell)

    return {
        "checks": checks,
        "all_passed": all(checks.values()),
        "transverse_derivative": str(derivative),
        "mixed_derivative": "1/8",
        "monotonicity_scope": "rho > 1/2, tau_p >= 0, z >= 0, with other coefficients fixed",
        "threshold_scope": "Balanced costs in a neighborhood of the reference critical pair",
    }


def profile(rho, slope, eta0=1, eta1=1, v=2, phi0=0, lam=1):
    """Arbitrary-precision primitive-coefficient evaluation."""
    eta0, eta1, v, phi0, lam = map(mp.mpf, [eta0, eta1, v, phi0, lam])
    b = 1 - rho
    c = lam * b
    h = eta1 + v + 2 * c
    d = v + c
    k = -(h * d - c * lam / 2) / (h**2 - c**2)
    ell = -(h * lam / 2 - c * d) / (h**2 - c**2)
    g = -b / (h + c)
    response = ell * (1 + 1 / slope) + g * rho * lam
    f = lam * (mp.mpf(".5") - rho) * response - lam * rho**2
    tau = (d + c * (response + rho)) / h
    q0 = phi0 + v + lam
    aa = q0 + f - tau * d
    hh = eta0 + lam + q0 + 2 * f - h * tau**2
    cap_c = lam * (mp.mpf(".5") - rho) - tau * c
    cap_d = -rho - tau * b
    pp = aa + cap_c * ell
    qq = lam * (1 - tau) / 2 + cap_c * k
    cap_r = rho * lam * (cap_d + cap_c * g)
    mplus = eta0 + 3 * lam / 2 + pp + qq + 2 * cap_r
    mminus = eta0 + lam / 2 + pp - qq
    return dict(H=hh, A=aa, psi=slope * hh + aa, tau=tau, h=h, c=c,
                ell=ell, g=g, d=d, Mplus=mplus, Mminus=mminus)


def normalized_slopes(rho):
    a2 = (8 * rho**7 - 116 * rho**6 + 652 * rho**5 - 1572 * rho**4
          + 250 * rho**3 + 6641 * rho**2 - 12632 * rho + 7363)
    a1 = (-4 * rho**6 + 58 * rho**5 - 222 * rho**4 - 88 * rho**3
          + 2165 * rho**2 - 4362 * rho + 2750)
    a0 = -(2 * rho**2 - 6 * rho + 1) * (2 * rho**3 - 14 * rho**2 + 16 * rho + 5)
    steep = (-a1 - mp.sqrt(a1**2 - 4 * a2 * a0)) / (2 * a2)
    shallow = a0 / (a2 * steep)
    return steep, shallow


def record_diagnostics(epsilon, branch, slope, params, delta, sigma, cap):
    curvature = params["H"]
    change = abs(delta) / curvature
    bounded_change = min(change, cap)
    gain = delta**2 / (2 * curvature)
    bounded_gain = abs(delta) * bounded_change - curvature * bounded_change**2 / 2
    return {
        "epsilon": float(epsilon), "branch": branch,
        "rho": float(2 - mp.sqrt(2) + epsilon), "slope": float(slope),
        "curvature": float(curvature), "Mplus": float(params["Mplus"]),
        "Mminus": float(params["Mminus"]), "order_sd": float(change / sigma),
        "bounded_order_sd": float(bounded_change / sigma),
        "inferred_type_sd": float(change / (abs(slope) * sigma)),
        "bounded_inferred_type_sd": float(bounded_change / (abs(slope) * sigma)),
        "gain": float(gain), "bounded_gain": float(bounded_gain),
        "gain_over_lambda_sigma_squared": float(gain / sigma**2),
        "bounded_gain_over_lambda_sigma_squared": float(bounded_gain / sigma**2),
        "bound": float(cap * abs(delta)),
        "curvature_high_precision": mp.nstr(curvature, 65),
        "gain_high_precision": mp.nstr(gain, 65),
    }


def numerical_checks():
    mp.mp.dps = 80
    rc = 2 - mp.sqrt(2)
    delta = mp.mpf(".01")
    sigma = mp.mpf(1)
    cap = mp.mpf(".25")
    rows = []
    max_residual = mp.mpf(0)
    for eps_float in np.geomspace(1e-8, .1, 250):
        epsilon = mp.mpf(str(eps_float))
        for branch, slope in zip(["steep", "shallow"], normalized_slopes(rc + epsilon)):
            coeff = profile(rc + epsilon, slope)
            assert coeff["H"] > 0 and coeff["Mplus"] > 0 and coeff["Mminus"] > 0
            max_residual = max(max_residual, abs(coeff["psi"]))
            rows.append(record_diagnostics(epsilon, branch, slope, coeff,
                                           delta, sigma, cap))

    balanced = []
    for eta1 in map(mp.mpf, [".95", "1", "1.05"]):
        for phi0 in map(mp.mpf, ["0", ".025", ".05"]):
            for v in map(mp.mpf, ["1.9", "2", "2.1"]):
                eta0 = eta1 + phi0
                rho = 1 + eta0 - mp.sqrt(eta0**2 + eta1)
                b = 1 - rho
                h = eta1 + v + 2 * b
                d = v + b
                ell = -(h / 2 - b * d) / (h**2 - b**2)
                g = -b / (h + b)
                response = (h - d) / b - rho
                slope_denominator = response - ell - g * rho
                slope = ell / slope_denominator
                coeff = profile(rho, slope, eta0=eta0, eta1=eta1, v=v, phi0=phi0)
                residual = max(abs(coeff["H"]), abs(coeff["A"]), abs(coeff["tau"] - 1))
                assert residual < mp.mpf("1e-70")
                assert 0 < rho < 1 and slope != 0 and coeff["Mplus"] > 0 and coeff["Mminus"] > 0
                balanced.append({
                    "eta0": float(eta0), "eta1": float(eta1), "phi0": float(phi0),
                    "v": float(v), "lambda": 1., "rho_c": float(rho),
                    "s_c": float(slope), "slope_denominator": float(slope_denominator),
                    "continuation_determinant": float(h**2 - b**2),
                    "Mplus": float(coeff["Mplus"]), "Mminus": float(coeff["Mminus"]),
                    "critical_residual": float(residual),
                })

    epsilon = mp.mpf(".001")
    slope = normalized_slopes(rc + epsilon)[1]
    original = profile(rc + epsilon, slope)
    scale = mp.mpf(7)
    rescaled = profile(rc + epsilon, slope, eta0=1 / scale, eta1=1 / scale,
                       v=2 / scale, lam=1 / scale)
    original_shift = delta / original["H"]
    scaled_shift = delta / rescaled["H"]
    original_capped = min(abs(original_shift), cap)
    scaled_capped = min(abs(scaled_shift), scale * cap)
    original_gain = abs(delta) * original_capped - original["H"] * original_capped**2 / 2
    scaled_gain = abs(delta) * scaled_capped - rescaled["H"] * scaled_capped**2 / 2
    scaling_errors = {
        "normalized_order": float(abs(original_shift / sigma - scaled_shift / (scale * sigma))),
        "normalized_inference": float(abs(original_shift / (slope * sigma)
                                           - scaled_shift / (slope * scale * sigma))),
        "normalized_bounded_gain": float(abs(original_gain / sigma**2
                                              - scaled_gain / ((1 / scale) * (scale * sigma)**2))),
    }
    assert max(scaling_errors.values()) < 1e-70
    return rows, balanced, {
        "precision_decimal_digits": mp.mp.dps,
        "max_slope_equation_residual": float(max_residual),
        "balanced_scenarios": len(balanced),
        "max_balanced_critical_residual": max(row["critical_residual"] for row in balanced),
        "minimum_balanced_mean_eigenvalue": min(min(row["Mplus"], row["Mminus"]) for row in balanced),
        "minimum_balanced_slope_magnitude": min(abs(row["s_c"]) for row in balanced),
        "quantity_scale_errors": scaling_errors,
        "boundary_example": next(row for row in rows if row["branch"] == "shallow"),
        "scope": "Synthetic prescribed-assessment diagnostics, not estimates from market prices",
    }


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def draw_figure(rows):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "svg.fonttype": "none",
    })
    blue, green, gray = "#23668b", "#168477", "#777777"
    fig, axes = plt.subplots(2, 2, figsize=(8.2, 5.6), layout="constrained")
    shallow = [row for row in rows if row["branch"] == "shallow"]
    steep = [row for row in rows if row["branch"] == "steep"]
    xx = np.array([row["epsilon"] for row in shallow])
    specifications = [
        ("order_sd", "bounded_order_sd", r"$|\Delta a_i|/\sigma_i$", "A  Corrective order"),
        ("inferred_type_sd", "bounded_inferred_type_sd", r"$|\Delta\widehat\theta_i|/\sigma_i$", "B  Inferred inventory"),
        ("gain_over_lambda_sigma_squared", None, r"Gain / $(\lambda\sigma_i^2)$", "C  Unrestricted gain"),
        ("bounded_gain_over_lambda_sigma_squared", None, r"Gain / $(\lambda\sigma_i^2)$", "D  Gain with correction cap"),
    ]
    for index, (ax, spec) in enumerate(zip(axes.flat, specifications)):
        key, capped_key, ylabel, title = spec
        shade = green if index == 3 else blue
        label = "Shallow, capped" if index == 3 else "Shallow, unrestricted"
        ax.loglog(xx, [row[key] for row in shallow], color=shade, lw=1.9, label=label)
        if capped_key:
            ax.loglog(xx, [row[capped_key] for row in shallow], color=green,
                      lw=1.7, ls="--", label="Shallow, capped")
        ax.loglog(xx, [row[key] for row in steep], color=gray, lw=1.5,
                  label="Steep, capped" if index == 3 else "Steep, unrestricted")
        if index == 3:
            ax.axhline(.0025, color="0.2", lw=1, ls=":", label=r"$B|\delta_0|/(\lambda\sigma_i^2)$")
        ax.set(title=title, ylabel=ylabel, xlim=(1e-8, .1))
        ax.grid(alpha=.2, linewidth=.6)
        ax.set_xticks([1e-8, 1e-6, 1e-4, 1e-2])
        if index >= 2:
            ax.set_xlabel(r"Distance above critical retention $\rho-\rho_c$")
        ax.legend(frameon=False, fontsize=7.8, loc="best")
    for extension in ["pdf", "png", "svg"]:
        fig.savefig(FIG / f"mechanism_displacements.{extension}", dpi=220)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    exact = exact_checks()
    rows, balanced, numerical = numerical_checks()
    write_csv(OUT / "dimensionless_corrections.csv", rows)
    write_csv(OUT / "balanced_threshold_checks.csv", balanced)
    (OUT / "verification.json").write_text(json.dumps({"symbolic": exact, "numerical": numerical}, indent=2) + "\n")
    draw_figure(rows)
    print(json.dumps({"exact_checks_passed": len(exact["checks"]),
                      "numerical": numerical}, indent=2))


if __name__ == "__main__":
    main()
