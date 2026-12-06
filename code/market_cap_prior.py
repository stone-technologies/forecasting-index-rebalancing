"""Analytic market-cap prior and probability-error illustration.

All parameters in this figure are constructed. No market observations or
empirical calibration coefficients enter this calculation.
Run from any working directory with Python 3 and the project requirements.
"""
from pathlib import Path
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import binom, norm


from paths import OUTPUT_ROOT as ROOT
OUT = ROOT / "results" / "market_cap_prior"
FIG = ROOT / "figures"


def inclusion_probability(log_gap, sessions, sigma=0.30, log_drift=0.0):
    """Physical probability of the fixed event D_R >= 0.

    sessions/252 is the time to reference in years. sigma is the annualized
    standard deviation of the log-capitalization ratio, including covariance.
    """
    gap = np.asarray(log_gap, dtype=float)
    if sessions < 0 or sigma < 0:
        raise ValueError("sessions and sigma must be nonnegative")
    tau = float(sessions) / 252.0
    if tau == 0 or sigma == 0:
        return np.asarray(gap + log_drift * tau >= 0, dtype=float)
    return ndtr((gap + log_drift * tau) / (sigma * np.sqrt(tau)))


def sharp_gap_error(error, sessions, sigma=0.30):
    if sessions <= 0 or sigma <= 0:
        raise ValueError("the continuous modulus requires positive horizon and volatility")
    scale = sigma * np.sqrt(sessions / 252.0)
    return 2.0 * ndtr(abs(error) / (2.0 * scale)) - 1.0


def verify():
    sigma = 0.30
    checks = {}
    # Conditional Gaussian integration checks the martingale identity directly.
    maximum_tower_error = 0.0
    for initial_sessions, next_sessions in [(60, 20), (20, 5), (5, 1)]:
        innovation_scale = sigma * np.sqrt((initial_sessions - next_sessions) / 252)
        for gap in [-0.12, -0.025, 0.0, 0.025, 0.12]:
            conditional_mean = quad(
                lambda z: float(inclusion_probability(gap + innovation_scale * z, next_sessions))
                * norm.pdf(z), -10, 10, epsabs=2e-12, epsrel=2e-12,
            )[0]
            target = float(inclusion_probability(gap, initial_sessions))
            maximum_tower_error = max(maximum_tower_error, abs(conditional_mean - target))
    checks["maximum_martingale_integration_error"] = maximum_tower_error

    maximum_modulus_error = 0.0
    maximum_grid_excess = -1.0
    for sessions in [5, 20, 60]:
        for error in [0.001, 0.02, 0.10]:
            center = -error / 2
            actual = float(inclusion_probability(center + error, sessions)
                           - inclusion_probability(center, sessions))
            exact = float(sharp_gap_error(error, sessions))
            maximum_modulus_error = max(maximum_modulus_error, abs(actual - exact))
            grid = np.linspace(-0.5, 0.5, 20001)
            differences = np.abs(inclusion_probability(grid + error, sessions)
                                 - inclusion_probability(grid, sessions))
            maximum_grid_excess = max(maximum_grid_excess, float(differences.max() - exact))
    checks["maximum_sharp_modulus_error"] = maximum_modulus_error
    checks["maximum_grid_excess_above_modulus"] = maximum_grid_excess

    maximum_sampling_error = 0.0
    for p in [0.01, 0.1, 0.5, 0.9, 0.99]:
        for n in [10, 40, 200]:
            k = np.arange(n + 1)
            mse = float(np.dot(binom.pmf(k, n, p), (k / n - p) ** 2))
            maximum_sampling_error = max(maximum_sampling_error, abs(n * mse - p * (1 - p)))
    checks["maximum_binomial_variance_identity_error"] = maximum_sampling_error
    checks["reference_indicator"] = inclusion_probability([-0.01, 0.0, 0.01], 0).tolist()
    checks["market_data_used"] = False
    checks["all_checks_pass"] = bool(maximum_tower_error < 1e-10
                                    and maximum_modulus_error < 1e-12
                                    and maximum_grid_excess < 1e-12
                                    and maximum_sampling_error < 1e-12)
    if not checks["all_checks_pass"]:
        raise AssertionError(checks)
    return checks


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    checks = verify()
    gap = np.linspace(-0.20, 0.20, 801)
    horizons = [5, 20, 60]
    palette = ["#145f57", "#326e96", "#7c8084"]
    styles = ["-", "--", ":"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.titlesize": 10, "axes.labelsize": 9,
                         "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.75))
    rows = []
    for horizon, color, style in zip(horizons, palette, styles):
        p = inclusion_probability(gap, horizon)
        label = f"{horizon} sessions to reference"
        axes[0].plot(100 * gap, p, color=color, ls=style, lw=1.8, label=label)
        axes[1].plot(100 * gap, p * (1-p), color=color, ls=style, lw=1.8)
        rows.extend({"log_cap_gap": float(d), "sessions_to_reference": horizon,
                     "relative_volatility_annual": 0.30, "physical_probability": float(x),
                     "normalized_expected_sampling_loss": float(x * (1-x))}
                    for d, x in zip(gap, p))
    axes[0].set_title("A  Inclusion probability", loc="left")
    axes[1].set_title("B  Probability contribution to loss", loc="left")
    axes[0].set_ylabel(r"$p=\mathbb{P}(D_R\geq 0\mid\mathcal{F}_t)$")
    axes[1].set_ylabel(r"$n\,\mathbb{E}[\mathrm{Reg}]/\Lambda_s=p(1-p)$")
    axes[0].set_ylim(-0.015, 1.015)
    axes[1].set_ylim(-0.004, 0.26)
    axes[0].set_yticks([0, .25, .5, .75, 1.0])
    axes[1].set_yticks([0, .05, .10, .15, .20, .25])
    for ax in axes:
        ax.set_xlim(-20, 20)
        ax.set_xticks([-20, -10, 0, 10, 20])
        ax.set_xlabel(r"Buffered log-capitalization gap $100D_t$")
        ax.axvline(0, color="0.65", lw=.7, zorder=0)
        ax.grid(color="0.9", lw=.55)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3,
               frameon=False, bbox_to_anchor=(.51, -.005), fontsize=8)
    fig.subplots_adjust(left=.085, right=.985, top=.88, bottom=.27, wspace=.35)
    for extension in ["pdf", "svg", "png"]:
        fig.savefig(FIG / f"market_cap_prior.{extension}", dpi=240, bbox_inches="tight")
    plt.close(fig)
    with (OUT / "probability_and_sampling_loss.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    (OUT / "verification.json").write_text(json.dumps(checks, indent=2) + "\n")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
