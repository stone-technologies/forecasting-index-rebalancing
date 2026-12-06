"""Reproduce the Gaussian executed-order sensitivity calculation.

The first-order slope and posterior coefficient are solved jointly.  The
critical curve over the full algebraic interval is labelled as a candidate
curve.  Equilibrium claims for the plotted positive-curvature points use the
global unilateral verification in the supplement and the numerical checks
recorded here.  No empirical observations or fitted parameters are used.

Run from any directory with ``python code/noisy_execution.py``.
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

from paths import OUTPUT_ROOT as ROOT
OUT = ROOT / "results" / "noisy_execution"
FIG = ROOT / "figures"
mp.mp.dps = 65
RHO_C = 2 - mp.sqrt(2)
S_C = (163 - 116 * mp.sqrt(2)) / 49
EPS_STAR = S_C * S_C / 4
HALF = mp.mpf("0.5")
NOISE_RATIOS = (mp.mpf("0"), mp.mpf("0.02"), mp.mpf("0.10"))


def coefficients(rho, s, epsilon, *, eta0=1, eta1=1, L=2,
                 phi0=0, phi1=0, lam=1):
    """Evaluate the posterior, continuation, curvature and mean equations.

    Inputs may be ordinary scalars or mpmath numbers.  A root of ``psi`` is
    stationary only.  Check ``H >= 0`` and nonsingular means before treating
    it as an equilibrium.  This routine makes no branch-selection claim.
    """
    rho, s, epsilon, eta0, eta1, L, phi0, phi1, lam = map(
        mp.mpf, (rho, s, epsilon, eta0, eta1, L, phi0, phi1, lam))
    if not (0 <= rho <= 1 and epsilon >= 0 and eta0 > 0 and eta1 > 0
            and lam > 0 and L >= 0 and phi0 >= 0 and phi1 >= 0):
        raise ValueError("Parameters are outside the stated executed-order game.")
    if s * s + epsilon == 0:
        raise ValueError("The posterior coefficient is undefined at s=epsilon=0.")
    K = s / (s * s + epsilon)
    b = 1 - rho
    c = lam * b
    h = eta1 + phi1 + L + 2 * c
    d = phi1 + L + c
    den = h * h - c * c
    assert h > 0 and den > 0
    k = -(h * d - c * lam / 2) / den
    ell = -(h * lam / 2 - c * d) / den
    g = -b / (h + c)
    beta = 1 / (h + c)
    r = ell * (1 + K) + g * rho * lam
    f = lam * (HALF - rho) * r - lam * rho * rho
    tau = (d + c * (r + rho)) / h
    Q0 = phi0 + phi1 + L + lam
    A = Q0 + f - tau * d
    H = eta0 + lam + Q0 + 2 * f - h * tau * tau
    C = lam * (HALF - rho) - tau * c
    D = -rho - tau * b
    P = A + C * ell
    Q = lam * (1 - tau) / 2 + C * k
    Rm = rho * lam * (D + C * g)
    F = tau - 1 + C * beta
    mean_diag = eta0 + lam + P + Rm
    mean_off = lam / 2 + Q + Rm
    return dict(rho=rho, s=s, epsilon=epsilon, K=K, b=b, c=c, h=h,
                d=d, k=k, ell=ell, g=g, beta=beta, r=r, f=f, tau=tau,
                Q0=Q0, A=A, H=H, C=C, D=D, P=P, Q=Q, Rm=Rm, F=F,
                mean_diag=mean_diag, mean_off=mean_off,
                Mplus=mean_diag + mean_off, Mminus=mean_diag - mean_off,
                psi=s * H + A, zeta=mp.sqrt(epsilon) / abs(s)
                    if s != 0 else mp.inf,
                posterior_fraction=epsilon / (s * s + epsilon))


def mean_orders(cf, alpha0=mp.mpf("0.6"), mean_alpha1=mp.mpf("0.4"),
                m1=mp.mpf("0.3"), m2=mp.mpf("-0.2")):
    """Solve equation (9) for the two mean intended/executed orders."""
    means = (mp.mpf(m1), mp.mpf(m2))
    rhs = [alpha0 - cf["F"] * mean_alpha1 - cf["P"] * means[i]
           - cf["Q"] * means[1-i] for i in range(2)]
    diagonal, off = cf["mean_diag"], cf["mean_off"]
    determinant = cf["Mplus"] * cf["Mminus"]
    if determinant == 0:
        raise ValueError("The mean system is singular.")
    orders = [(diagonal * rhs[i] - off * rhs[1-i]) / determinant
              for i in range(2)]
    residual = max(abs(diagonal * orders[i] + off * orders[1-i] - rhs[i])
                   for i in range(2))
    return orders, residual


def critical_slope(epsilon):
    """The algebraic root continuous from the noiseless shallow boundary."""
    if not 0 <= epsilon <= EPS_STAR:
        raise ValueError("No real critical candidate on this algebraic curve.")
    return (S_C - mp.sqrt(S_C * S_C - 4 * epsilon)) / 2


def slope_at(rho, epsilon, previous):
    """Newton continuation prevents switching to another stationary root."""
    fn = lambda s: coefficients(rho, s, epsilon)["psi"]
    root = mp.findroot(fn, previous, solver="newton", tol=mp.mpf("1e-55"),
                       maxsteps=60, verify=True)
    if abs(root - previous) > mp.mpf("0.15") * abs(previous):
        raise AssertionError("Continuation step left the intended local branch.")
    return root


def point_record(cf, ratio, gap, kind):
    orders, mean_residual = mean_orders(cf)
    residual = abs(cf["psi"])
    scale = 1 + abs(cf["s"] * cf["H"]) + abs(cf["A"])
    assert residual / scale < mp.mpf("1e-50")
    assert mean_residual < mp.mpf("1e-50")
    assert cf["Mplus"] > 0 and cf["Mminus"] > 0
    if kind == "strict equilibrium, numerical coefficient checks":
        assert cf["H"] > 0 and cf["epsilon"] >= 0
    else:
        assert abs(cf["H"]) < mp.mpf("1e-50")
        assert abs(cf["A"]) < mp.mpf("1e-50")
    record = {key: float(value) for key, value in cf.items()}
    record.update(noise_ratio=float(ratio), retention_gap=float(gap), kind=kind,
                  slope_residual=float(residual),
                  scaled_slope_residual=float(residual / scale),
                  mean_residual=float(mean_residual),
                  mean_order_1=float(orders[0]), mean_order_2=float(orders[1]))
    return record


def local_derivative(epsilon):
    s = critical_slope(epsilon)
    psi_s = mp.diff(lambda a: coefficients(RHO_C, a, epsilon)["psi"], s)
    psi_rho = mp.diff(lambda r: coefficients(r, s, epsilon)["psi"], RHO_C)
    H_s = mp.diff(lambda a: coefficients(RHO_C, a, epsilon)["H"], s)
    H_rho = mp.diff(lambda r: coefficients(r, s, epsilon)["H"], RHO_C)
    derivative_s = -psi_rho / psi_s
    kappa = H_rho + H_s * derivative_s
    # Independent closed form from derivatives in (K,rho) coordinates.
    A_K = (155 - 107 * mp.sqrt(2)) / 168
    H_K = mp.mpf(5) / 12 - mp.sqrt(2) / 4
    A_r = -HALF - 3 * mp.sqrt(2)
    H_r = -5 - 4 * mp.sqrt(2)
    kappa_closed = (H_r * A_K - H_K * A_r) / (A_K + s * H_K)
    derivative_error = abs(kappa - kappa_closed)
    assert derivative_error < mp.mpf("1e-50")
    assert psi_s != 0 and kappa > 0
    return dict(psi_s=float(psi_s), psi_rho=float(psi_rho),
                H_s=float(H_s), H_rho=float(H_rho),
                ds_drho=float(derivative_s), kappa=float(kappa),
                kappa_closed_form=float(kappa_closed),
                kappa_check_error=float(derivative_error))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def reproduce():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    # 201 candidates include the algebraic merging point.  No continuation
    # claim at that point is inferred from its algebraic feasibility.
    critical = []
    for index in range(201):
        ratio = mp.mpf(index) / 200
        epsilon = ratio * EPS_STAR
        cf = coefficients(RHO_C, critical_slope(epsilon), epsilon)
        critical.append(point_record(cf, ratio, mp.mpf(0),
            "algebraic critical candidate, no strict continuation asserted"))

    gaps = [mp.mpf(str(x)) for x in np.geomspace(1e-7, 2e-2, 161)]
    strict = []
    local = []
    for ratio in NOISE_RATIOS:
        epsilon = ratio * EPS_STAR
        previous = critical_slope(epsilon)
        derivative = local_derivative(epsilon)
        derivative.update(noise_ratio=float(ratio), epsilon=float(epsilon),
                          critical_slope=float(previous),
                          posterior_fraction=float(epsilon / (previous**2 + epsilon)))
        local.append(derivative)
        for gap in gaps:
            rho = RHO_C + gap
            s = slope_at(rho, epsilon, previous)
            cf = coefficients(rho, s, epsilon)
            strict.append(point_record(cf, ratio, gap,
                "strict equilibrium, numerical coefficient checks"))
            previous = s
    expected_kappa = (856 + 704 * mp.sqrt(2)) / 577
    assert abs(local[0]["kappa"] - float(expected_kappa)) < 1e-14

    # Fixed current-only forecast error, with the later forecast and its
    # conditional mean held exact.  The cap bounds intended corrections.
    delta, bound = mp.mpf("0.01"), mp.mpf("0.25")
    gains = []
    for row in strict:
        if row["noise_ratio"] != 0.1:
            continue
        H = mp.mpf(str(row["H"]))
        correction = min(bound, abs(delta) / H)
        bounded = abs(delta) * correction - H * correction**2 / 2
        unrestricted = delta**2 / (2 * H)
        assert 0 < bounded <= bound * abs(delta)
        assert bounded <= unrestricted * (1 + mp.mpf("1e-50"))
        gains.append({**row, "delta": float(delta), "B": float(bound),
                      "capped_correction": float(correction),
                      "capped_gain": float(bounded),
                      "unrestricted_gain": float(unrestricted),
                      "uniform_capped_bound": float(bound * abs(delta))})

    write_csv(OUT / "critical_candidates.csv", critical)
    write_csv(OUT / "verified_branch_points.csv", strict)
    write_csv(OUT / "correction_gains.csv", gains)
    audit = {
        "purpose": "Sensitivity analysis, not an empirical calibration",
        "precision_decimal_digits": mp.mp.dps,
        "parameters": dict(lam=1, eta0=1, eta1=1, L=2, phi0=0, phi1=0,
                           sigma_theta=1, alpha0=0.6, mean_alpha1=0.4,
                           inventory_means=[0.3, -0.2], delta=0.01, B=0.25),
        "rho_c": float(RHO_C), "s_c": float(S_C),
        "epsilon_star": float(EPS_STAR),
        "max_critical_noise_sd_over_inventory_sd": float(mp.sqrt(EPS_STAR)),
        "critical_candidates": len(critical),
        "strict_equilibrium_points": len(strict),
        "gain_points": len(gains),
        "noise_ratios_for_strict_points": [float(v) for v in NOISE_RATIOS],
        "retention_gap_range": [float(gaps[0]), float(gaps[-1])],
        "max_scaled_slope_residual": max(row["scaled_slope_residual"]
                                          for row in critical + strict),
        "max_mean_equation_residual": max(row["mean_residual"]
                                          for row in critical + strict),
        "max_critical_abs_H": max(abs(row["H"]) for row in critical),
        "min_strict_H": min(row["H"] for row in strict),
        "min_Mplus": min(row["Mplus"] for row in critical + strict),
        "min_Mminus": min(row["Mminus"] for row in critical + strict),
        "local_derivatives": local,
        "scope": [
            "Full critical curve is algebraic. The endpoint is not used to assert a strict branch.",
            "Every plotted positive-curvature point solves the joint posterior/slope equation.",
            "Positive curvature and nonsingular mean equations are checked pointwise.",
            "A finite numerical grid does not establish a global branch classification.",
            "The cap restricts a unilateral intended correction, not realized Gaussian orders.",
            "No market observations or fitted empirical parameters enter these calculations."
        ],
        "all_checks_passed": True,
    }
    (OUT / "verification.json").write_text(json.dumps(audit, indent=2) + "\n")
    plot(critical, strict, gains)
    print(json.dumps(audit, indent=2))


def plot(critical, strict, gains):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.1,
        "axes.labelsize": 7.2, "axes.titlesize": 8.0, "legend.fontsize": 6.3,
        "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white"})
    fig, axes = plt.subplots(1, 3, figsize=(5.25, 2.38))
    fig.subplots_adjust(left=0.10, right=0.99, top=0.84, bottom=0.245,
                        wspace=0.48)
    blue, teal, rust = "#255f85", "#12806e", "#a75029"
    ax = axes[0]
    ratio = np.array([row["noise_ratio"] for row in critical])
    slope = np.array([row["s"] / float(S_C) for row in critical])
    posterior = np.array([row["posterior_fraction"] for row in critical])
    ax.plot(ratio, slope, color=blue, ls="--", lw=1.2,
            label=r"$s_c(\epsilon)/s_c$")
    ax.plot(ratio, posterior, color=rust, ls=":", lw=1.4,
            label=r"$v_{\rm post}$")
    for n in NOISE_RATIOS:
        eps = n * EPS_STAR
        s = critical_slope(eps)
        ax.scatter([float(n)], [float(s/S_C)], s=12, color=blue, zorder=3)
        ax.scatter([float(n)], [float(eps/(s*s+eps))], s=12, color=rust, zorder=3)
    ax.set(xlim=(-0.035, 1.035), ylim=(-0.04, 1.04),
           xticks=(0, 0.5, 1), yticks=(0, 0.5, 1),
           xlabel=r"Noise variance $\epsilon/\epsilon_*$", ylabel="Ratio",
           title="(a) Critical candidates")
    ax.legend(loc="center left", frameon=False, handlelength=1.8, labelspacing=0.25)

    ax = axes[1]
    styles = [dict(color="#666666", ls=":", lw=1.8),
              dict(color=blue, ls="--", lw=1.1),
              dict(color=teal, ls="-", lw=0.9)]
    for ratio, style in zip(NOISE_RATIOS, styles):
        rows = [row for row in strict if row["noise_ratio"] == float(ratio)]
        xx = [1e3 * row["retention_gap"] for row in rows]
        yy = [row["H"] for row in rows]
        ax.plot(xx, yy, **style, label=f"{float(ratio):g}")
    ax.set(xlim=(0, 20.4), ylim=(0, 0.063), xticks=(0, 10, 20),
           yticks=(0, 0.03, 0.06),
           xlabel=r"Retention gap $10^3(\rho-\rho_c)$", ylabel=r"Curvature $H$",
           title="(b) Verified equilibria")
    ax.legend(title=r"$\epsilon/\epsilon_*$", title_fontsize=6.3, frameon=False,
              loc="upper left", handlelength=1.7, borderpad=0.1, labelspacing=0.18)

    ax = axes[2]
    xx = [row["retention_gap"] for row in gains]
    ax.plot(xx, [row["unrestricted_gain"] for row in gains], color=blue,
            lw=1.3, label="Unrestricted")
    ax.plot(xx, [row["capped_gain"] for row in gains], color=teal,
            lw=1.4, label="Capped")
    ax.axhline(gains[0]["uniform_capped_bound"], color="#777777", lw=0.8,
               ls=":", label=r"$B|\delta|$")
    ax.set(xscale="log", yscale="log", xlim=(8e-8, 0.025),
           xticks=(1e-7, 1e-4, 1e-2), yticks=(1e-3, 1e-1, 1e1),
           xlabel=r"Retention gap $\rho-\rho_c$", ylabel="Correction gain",
           title="(c) Forecast correction")
    ax.minorticks_off()
    ax.legend(frameon=False, loc="upper right", handlelength=1.6,
              borderpad=0.1, labelspacing=0.25)
    for ax in axes:
        ax.grid(axis="y", color="#dddddd", linewidth=0.45, alpha=0.8)
        ax.set_axisbelow(True)
    fig.savefig(FIG / "noisy_execution_sensitivity.pdf")
    fig.savefig(FIG / "noisy_execution_sensitivity.png", dpi=240)
    plt.close(fig)


if __name__ == "__main__":
    reproduce()
