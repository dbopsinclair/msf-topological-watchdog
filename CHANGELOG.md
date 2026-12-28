# Changelog

## 1.0.0 (2026-12-28)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25721702

- `test_donnees_reelles/`: road test repeated with TraffiDent version 8 (`LISEZMOI_v8.md`, `tables_v8/`, amendment 2 of the protocol). It replaces the first test, made with version 5, whose files are kept.
- `verifications/`: exact check of Corollary 2, ties between edge costs, realized false-alarm rates of the turnover, scale of the two terms of the score.
- `figures/`: the axis of Figure 2 now reads "Target false alarms".
- `CITATION.cff`: ORCID of Sinclair Dagha Namekong.
- `validation_cad_deltacon/`: CAD and DeltaCon compared with the published results. CAD is confirmed. DeltaCon follows the printed formula, which differs from the authors' code; the effect of their coefficients is measured. No earlier table is changed.
- `chaine_complete/`: evaluation of the complete monitoring chain at the step of the alarm, and comparison of failures of equal amplitude on critical and redundant edges. The protocol was pushed before the main runs. No earlier result changes.
- Code, protocols, tables and raw outputs of the critical evaluation. The package published in July 2026 is kept in `previous_version/`.
- `confirm.py`, `analyze.py` and `analyze_operating_point.py` now read the per-stream files in sorted order. They used the order given by the file system, on which the bootstrap intervals of the localization tables depend.
- `redaction_article1/confirmation/localization_onset.csv` (Table 4) was computed again with this order. Only the bounds `lo` and `hi` changed, by less than 0.001; the means are the same. Rounded to three decimals, four bounds of Table 4 change: impact, MSF certificate, lower bound, 0.743 to 0.742; impact, per-edge control, lower bound, 0.275 to 0.276; cause, CAD, upper bound, 0.925 to 0.924; cause, DeltaCon-Attr at reference size, lower bound, 0.857 to 0.856.
- The localization tables of the first campaign (`test_lambda2_msf/tables/`) were not computed again, because its per-stream outputs are not stored. Their intervals can move by about 0.001.
