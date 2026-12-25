# Campagne de confirmation (22/12/2026)

960 nouveaux flux (840 avec événement, 120 sans), graines décalées de 50 000 000. Seuils, méthodes et mesures repris sans changement de `test_lambda2_msf/`.

- `two_stage_nouvelles_graines.py` : copie de `test_lambda2_msf/code/two_stage.py` ; seule la ligne des graines (l. 166) change.
- `confirm.py` : calcul de tous les tableaux de ce dossier.

Relancer (environ 40 min sur 4 cœurs) : copier ces deux fichiers dans une copie de `test_lambda2_msf/code/`, le premier sous le nom `two_stage.py`, et placer `test_lambda2_msf/tables/thresholds.json` dans `res/`. Puis :

    python two_stage.py --config cfg.json --out res --stage bench
    python confirm.py res <test_lambda2_msf/tables/thresholds_max.json> tables
