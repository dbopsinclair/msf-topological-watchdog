# MSF Topological Watchdog — Experimental Reproducibility Package

This repository contains the experimental reproducibility package for the paper:

**Selective Topological Event Detection via Minimum Spanning Forests in Dynamic Graphs**

The repository is intentionally focused on experiments. It does **not** contain the LaTeX manuscript sources. It contains only the code, tests, configurations, and scripts needed to reproduce the synthetic benchmark tables and figures.

## What is tested?

The code evaluates a selective topological watchdog based on the canonical Minimum Spanning Forest (MSF). The method is designed to detect **MSF-visible structural ruptures**, not arbitrary dynamic-graph distribution shifts.

The strict mode uses

\[
\Delta_{\mathrm{Topo}}^{\mathrm{MSF}}(t)
=
\alpha_H d_H(t)+\alpha_W d_W(t),
\quad \alpha_\rho=0.
\]

The redundancy-aware mode adds the exploratory replacement-margin term \(d_\rho(t)\).

## Repository structure

```text
.
├── experiments_watchdog_q1.py       # Main experimental benchmark
├── configs/
│   ├── default_q1.json              # Full benchmark configuration
│   └── smoke_ci.json                # Fast CI configuration
├── scripts/
│   ├── run_smoke_experiment.py      # Reviewer/CI smoke run
│   └── run_full_experiments.py      # Full benchmark run
├── tests/
│   └── test_watchdog_core.py        # Unit tests
├── .github/workflows/
│   └── reproducibility.yml          # GitHub Actions workflow
├── requirements.txt
├── README_REVIEWER.md
├── CITATION.cff
└── LICENSE
```

## Installation

```bash
python -m venv .venv
source .venv/bin/activate      # Linux/macOS
# .venv\Scripts\activate       # Windows PowerShell

python -m pip install --upgrade pip
pip install -r requirements.txt
```

## Quick reviewer test

```bash
pytest -q
python scripts/run_smoke_experiment.py
```

Expected output:

```text
results_smoke/
├── experiment_config.json
├── tables/
│   └── all_raw_results.csv
└── ...
```

## Full synthetic benchmark

```bash
python scripts/run_full_experiments.py
```

or directly:

```bash
python experiments_watchdog_q1.py \
  --runs 30 \
  --n 500 \
  --T 600 \
  --warmup 60 \
  --K 50 \
  --kappa 4.0 \
  --horizon 10 \
  --avg_degree 8 \
  --sigma 0.02 \
  --phi 0.6 \
  --topologies er,ba,ws,rgg \
  --outdir results_q1
```

For a more stable final benchmark, use `--runs 50`.

## Main outputs

The benchmark writes:

```text
results_q1/
├── experiment_config.json
├── tables/
│   ├── all_raw_results.csv
│   ├── raw_*.csv
│   ├── table_*.csv
│   └── table_*.tex
└── figures/
    ├── score_dynamics_modes.pdf
    └── scalability_throughput.pdf
```

## Methodological note

The repository distinguishes three evaluation regimes:

1. **MSF-visible ruptures**: events that directly affect the critical MSF skeleton.
2. **Near-critical redundancy loss**: exploratory tests for replacement-margin monitoring.
3. **MSF-invisible redundant-region changes**: stress tests where the strict MSF detector is expected to remain selective.

Thus, the repository supports the paper's central claim: the method is a **selective, calibrated, localizable MSF-visible watchdog**, not a universal graph change-point detector.

## Citation

Please cite the paper and this repository using the metadata in `CITATION.cff`.
