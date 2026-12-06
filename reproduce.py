#!/usr/bin/env python3
"""Reproduce the paper's theoretical figures and simulation experiments."""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quick", action="store_true",
        help="Use 200 allocation repetitions and 3 timing repetitions; full defaults are 2000 and 20.",
    )
    parser.add_argument(
        "--output", type=Path, default=ROOT,
        help="Parent directory for results/ and figures/ (default: repository root).",
    )
    args = parser.parse_args()
    output = args.output.resolve()
    logs = output / "results" / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    environment = dict(os.environ, FORECAST_OUTPUT_ROOT=str(output), MPLBACKEND="Agg")
    repetitions, timing_repetitions = (200, 3) if args.quick else (2000, 20)
    steps = [
        ("unit_tests", ["-m", "unittest", "discover", "-s", "tests", "-p", "test_*.py", "-v"]),
        ("retention_boundary", ["code/region_figure.py"]),
        ("market_cap_prior", ["code/market_cap_prior.py"]),
        ("forecast_experiments", ["code/forecast_experiments.py", "--repetitions", str(repetitions),
                                  "--timing-repetitions", str(timing_repetitions)]),
        ("bounded_corrections", ["code/bounded_corrections.py"]),
        ("cost_mechanism", ["code/cost_mechanism.py"]),
        ("noisy_execution", ["code/noisy_execution.py"]),
        ("region_audit", ["code/verify_region.py"]),
        ("market_cap_cost_audit", ["code/verify_market_cap_equilibrium.py"]),
        ("noisy_boundary_audit", ["code/audit_noisy_execution.py"]),
        ("noisy_primitive_cost_audit", ["code/audit_noisy_costs.py"]),
    ]
    started = time.perf_counter()
    completed = []
    mode = "quick" if args.quick else "full"
    print(f"Running {mode} reproduction: all inputs are simulated or constructed.", flush=True)
    if args.quick:
        print("Monte Carlo sample sizes are reduced; numerical and symbolic audits are unchanged.", flush=True)
    for name, command in steps:
        step_started = time.perf_counter()
        log_path = logs / (name + ".log")
        print(f"  {name} ...", end="", flush=True)
        with log_path.open("w", encoding="utf-8") as stream:
            result = subprocess.run(
                [sys.executable, *command], cwd=ROOT, env=environment,
                stdout=stream, stderr=subprocess.STDOUT, check=False,
            )
        duration = time.perf_counter() - step_started
        if result.returncode:
            print(f" FAILED; see {log_path}", flush=True)
            print(log_path.read_text(encoding="utf-8")[-8000:], file=sys.stderr)
            return result.returncode
        print(f" passed ({duration:.1f}s)", flush=True)
        completed.append({"step": name, "seconds": duration,
                          "log": str(log_path.relative_to(output))})
    manifest = {
        "status": "passed", "mode": mode,
        "scope": "Theoretical and simulation results only. No market data or empirical calibration.",
        "allocation_repetitions": repetitions,
        "timing_repetitions": timing_repetitions,
        "seeds": {"allocation": 20261202, "rank_timing": 303151, "integer_audit": 1917},
        "random_generator": "NumPy Generator, PCG64",
        "python": platform.python_version(),
        "packages": {name: importlib.metadata.version(name)
                     for name in ["numpy", "scipy", "matplotlib", "mpmath", "sympy"]},
        "source_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted((ROOT / "code").glob("*.py"))},
        "steps": completed,
        "elapsed_seconds": time.perf_counter() - started,
    }
    target = output / "results" / "run_manifest.json"
    target.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Completed in {manifest['elapsed_seconds']:.1f}s.")
    print(f"Figures: {output / 'figures'}")
    print(f"Results: {output / 'results'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
