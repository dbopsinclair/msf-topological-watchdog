# Minimum Spanning Forests for Event Detection, Fault Localization and Repair in Dynamic Weighted Graphs: A Critical Evaluation

Code, protocols, result tables and raw simulation outputs of the article by Sinclair Dagha Namekong, Abbel Wadoufey and Dayang Paul.

The article asks whether the changes of a minimum spanning forest (MSF) tell when a weighted graph changed, what caused the change, and what to repair first. In the settings tested, the MSF did not replace a detector, a fault locator or a repair policy. The unfavorable results are all included here.

## Quick check

Python 3.13; versions are pinned in `requirements.txt`.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows PowerShell: .venv\Scripts\activate
pip install -r requirements.txt pytest

pytest -q                          # about a minute: simulates streams again and compares them with the stored outputs
python scripts/rebuild_tables.py   # about 3 minutes on 4 cores: recomputes 61 tables from the raw outputs and compares them
```

`rebuild_tables.py` writes only in `work/` and returns an error if a table differs from the stored one. The first campaign's localization intervals can move by about 0.001 when it is simulated again (see `CHANGELOG.md`).

## Contents

Table letters are those of the S1 File; A to M correspond to Tables S1 to S13 of the supplement.

| Folder | Content | Used for |
|---|---|---|
| `test_lambda2_msf/` | simulator, detectors, localizers; first campaign | Tables A to C, 4 (last column) |
| `redaction_article1/confirmation/` | confirmatory campaign, new seeds | Tables 4, 5, A, B |
| `temoin_somme_couts/` | terms of the MSF score, controls without a graph, compensated events, drift-free cause score | Tables 2, 3, 8 (F0), E, F, J; Figures 2 and 4 |
| `test_critere_externe/` | repair task | Tables 6 and 7, Figure 3 |
| `robustesse/` | 108 conditions, power-grid topologies | Tables 8, E to I, M, Figures 4 and 5 |
| `test_donnees_reelles/` | road accidents: test with TraffiDent version 8 (`LISEZMOI_v8.md`, `tables_v8/`). The first test, with version 5 (`LISEZMOI.md`, `tables/`), is kept but no longer used | Table 11 |
| `relecture_v2/`, `relecture_v3/` | additional checks, made after the results were known | Components of the score and repair task, Tables 7 and D |
| `complements_v5/` | additional controls: thresholds on separate streams, CUSUM, detection delay, random ties | Detection and repair task, Tables K and L |
| `validation_cad_deltacon/` | CAD and DeltaCon against the published results and the code of the DeltaCon authors; effect on the tables; ties between edge costs | Table 2 (authors' coefficient); checks of the baselines, power grids |
| `chaine_complete/` | complete chain: alarm, then localization and repair at the step of the alarm; failures of equal amplitude on critical and redundant edges | Tables 9 and 10 |
| `verifications/` | exact check of Corollary 2, forest of the library against the canonical forest, realized false-alarm rates of the turnover, scale of the two terms of the score | Corollary 2, the small example, the terms of the score, power grids |
| `figures/` | scripts of the figures (`make_figures_plos.py`: journal format); `make_example.py` computes the small example of the introduction | Figures 1 to 5 |
| `raw/` | per-stream outputs of the confirmatory and robustness campaigns; per-stream table and event-free calibration streams of the first campaign; 240 separate event-free streams (`calibration_v5.npz`); outputs of `chaine_complete/` | Input of `rebuild_tables.py`; forest changes without any event |
| `tests/`, `scripts/` | automatic checks | |
| `previous_version/` | package published here in July 2026 for an earlier version of the article | Not used by the article |

The folder notes (`LISEZMOI.md`) and protocols (`PROTOCOLE.md`) are in French.

## What can be recomputed

| Results | How |
|---|---|
| Confirmatory campaign, robustness, repair, additional controls, complete chain and selectivity, road accidents (from the stored scores) | `scripts/rebuild_tables.py`, from the stored outputs |
| Corollary 2 and ties | `python verifications/corollary2.py` and `python verifications/ties.py`, a few seconds each; `pytest` compares their output with the stored one |
| Terms of the score, turnover | `python verifications/composite.py work/confirm.npz` and `python verifications/far_turnover.py work/confirm.npz`, after `rebuild_tables.py` |
| CAD and DeltaCon against the published values | see `validation_cad_deltacon/LISEZMOI.md`; about 35 minutes on 4 cores for the effect on the tables. The per-stream detection signals are not stored here |
| Figures | `python figures/make_figures.py . <out dir>` and `python figures/make_example.py <out dir>` |
| First campaign (`test_lambda2_msf/tables/`) | simulate it again, about 45 minutes on 4 cores: see its `LISEZMOI.md`. Its per-stream outputs are not stored here |
| Compensated events | simulate them again, about 6 minutes on 4 cores (below) |
| Road accidents, from the traffic speeds | download the data first (below) |

## Run the simulations again

The programs share the simulator, so copy them into one folder:

```bash
mkdir -p work/new
cp */code/*.py test_lambda2_msf/code/cfg.json work/new/
cd work/new
python robust.py cal out && python robust.py event out && python robust.py n1 out   # add --only grid118 for a run of a few seconds
python compensated.py out_compensated 30
python external.py ../../test_lambda2_msf/tables/thresholds.json repair_runs.csv
```

For the confirmatory campaign and the other experiments, follow the `LISEZMOI.md` of each folder.

All seeds are fixed in the code. Offsets: first campaign 10 000; confirmatory campaign 50 000 000; repair task 60 000 000; robustness 70 000 000; compensated events 90 000 000; separate event-free streams 110 000 000; complete chain 130 000 000 and 140 000 000; critical and redundant edges 150 000 000.

## Protocols

`test_critere_externe/PROTOCOLE.md`, `robustesse/PROTOCOLE.md`, `temoin_somme_couts/PROTOCOLE.md` and `complements_v5/PROTOCOLE.md` were written before the corresponding main runs. They were not registered publicly before these runs, so this order cannot be verified independently. `chaine_complete/PROTOCOLE.md` was pushed here with its code before its main runs (commit `3131db0`). The protocol of the road test (`test_donnees_reelles/code/PROTOCOLE.md`) has two amendments; the second was written before any method was run on version 8 of the data, but the results of the first test were known. `validation_cad_deltacon/` and `verifications/` have no protocol: these checks were made afterwards. Deviations are stated in the files.

## Third-party data

**Road data.** The traffic speeds and incidents are those of TraffiDent (also named XTraffic), distributed under CC BY-NC 4.0. They are **not** redistributed here. To obtain them, use the [Kaggle archive](https://www.kaggle.com/datasets/gpxlcj/xtraffic), version 8, or the scripts `zipget.py` and `get_v8.sh` in `test_donnees_reelles/code/`, which download only the files needed. The steps are in `test_donnees_reelles/LISEZMOI_v8.md`. The source must be credited, and commercial use is not allowed. Do not use version 5: its traffic files of 2023 are in the wrong station order.

**Power grids.** The test cases come with the `matpower` package and are not copied here.

## Baselines

CAD and DeltaCon were reimplemented from the publications. They were later compared with published values (`validation_cad_deltacon/`). For DeltaCon, the printed formula and the authors' code use different coefficients; both versions are given for the confirmatory campaign, and the other experiments use the printed formula unless stated otherwise. The authors' code is not redistributed, because its license does not allow it.

## License

The code is under the MIT License (see `LICENSE`). The files in `test_donnees_reelles/tables/`, `test_donnees_reelles/tables_v8/`, `test_donnees_reelles/tables_2023_non_alignees/` and the `road_*.csv` files of other folders are statistics computed from TraffiDent: they contain no original traffic record, and the non-commercial terms of that data set should be respected when reusing them.

## Citation

See `CITATION.cff`. Version 1.0.0 is archived on Zenodo: [10.5281/zenodo.25721702](https://doi.org/10.5281/zenodo.25721702).
