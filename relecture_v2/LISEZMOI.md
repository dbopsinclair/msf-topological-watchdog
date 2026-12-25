# Contre-tests de la relecture (22/12/2026)
Exploratoires, faits après avoir vu les résultats. Mêmes 480 flux que `test_critere_externe/`, k = 20 ; le certificat, CAD et « moins chères d'abord » redonnent exactement les valeurs enregistrées.
- `reclassement_msf.py` : copie de `test_critere_externe/code/external.py` avec d'autres classements des arêtes (résistance effective non calculée). À lancer dans un dossier contenant aussi `two_stage.py`, `experiments_watchdog_revised.py` et `cfg.json` de `test_lambda2_msf/code/`.
- `reclassement_msf_k20.csv` : résultats par flux. `analyse_reclassement.txt` : moyennes et différences appariées.
- `heterogeneite_reparation.txt` : différences par topologie et par régime, à partir de `repair_runs.csv`.
