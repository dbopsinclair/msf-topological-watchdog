#!/usr/bin/env python3
"""Run a fast reproducibility smoke experiment.

This script is intentionally small enough for GitHub Actions. It does not
replace the full benchmark used in the paper.
"""
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
cfg = json.loads((ROOT / "configs" / "smoke_ci.json").read_text(encoding="utf-8"))

cmd = [
    sys.executable,
    str(ROOT / "experiments_watchdog_q1.py"),
    "--runs", str(cfg["runs"]),
    "--n", str(cfg["n"]),
    "--T", str(cfg["T"]),
    "--warmup", str(cfg["warmup"]),
    "--K", str(cfg["K"]),
    "--kappa", str(cfg["kappa"]),
    "--horizon", str(cfg["horizon"]),
    "--avg_degree", str(cfg["avg_degree"]),
    "--sigma", str(cfg["sigma"]),
    "--phi", str(cfg["phi"]),
    "--topologies", cfg["topologies"],
    "--scenarios", cfg["scenarios"],
    "--outdir", str(ROOT / "results_smoke"),
]
if cfg.get("skip_scalability", True):
    cmd.append("--skip_scalability")
if cfg.get("skip_figures", True):
    cmd.append("--skip_figures")

print("Running:", " ".join(cmd))
subprocess.run(cmd, check=True)

expected = ROOT / "results_smoke" / "tables" / "all_raw_results.csv"
if not expected.exists():
    raise SystemExit(f"Expected output missing: {expected}")

print(f"Smoke experiment completed. Output: {expected}")
