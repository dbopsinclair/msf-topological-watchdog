# Reviewer instructions

This repository is designed to let reviewers verify the experimental pipeline quickly and independently.

## 1. Install dependencies

```bash
python -m venv .venv
source .venv/bin/activate      # Linux/macOS
# .venv\Scripts\activate       # Windows PowerShell

python -m pip install --upgrade pip
pip install -r requirements.txt
```

## 2. Run unit tests

```bash
pytest -q
```

## 3. Run the smoke experiment

```bash
python scripts/run_smoke_experiment.py
```

The smoke experiment is intentionally small and uses `configs/smoke_ci.json`. It verifies that the end-to-end pipeline runs, writes a configuration file, and exports raw results.

## 4. Run the full benchmark

```bash
python scripts/run_full_experiments.py
```

The full benchmark uses `configs/default_q1.json`.

## 5. Expected outputs

The full benchmark creates:

```text
results_q1/experiment_config.json
results_q1/tables/all_raw_results.csv
results_q1/tables/table_*.tex
results_q1/figures/score_dynamics_modes.pdf
results_q1/figures/scalability_throughput.pdf
```

## 6. Reproducibility guarantee

The script exports:

- all configuration parameters,
- random seeds through deterministic scenario offsets,
- raw per-run metrics,
- aggregated tables with 95% confidence intervals,
- LaTeX tables for the manuscript.

The strict MSF mode is the validated core. The redundancy-aware mode is included as an exploratory stress-test extension.
