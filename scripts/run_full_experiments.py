#!/usr/bin/env python3
"""Run the full Q1-style synthetic benchmark using configs/default_q1.json."""
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
cfg = json.loads((ROOT / "configs" / "default_q1.json").read_text(encoding="utf-8"))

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
    "--outdir", str(ROOT / "results_q1"),
]
if cfg.get("skip_scalability", False):
    cmd.append("--skip_scalability")
if cfg.get("skip_figures", False):
    cmd.append("--skip_figures")

print("Running:", " ".join(cmd))
subprocess.run(cmd, check=True)
