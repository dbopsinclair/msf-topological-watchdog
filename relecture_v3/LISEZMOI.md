# Contrôles faits pour la relecture de la v3 (22/12/2026)
Analyse faite après coup, sur les flux déjà connus des deux campagnes : ce n'est pas une confirmation.
- `termes_score.py` : recalcule d_H, d_W, le score 0,7/0,3 et la variation du coût total de toutes les arêtes, avec les tirages des deux campagnes (à lancer à côté de `two_stage.py`, `experiments_watchdog_revised.py`, `cfg.json`).
- `analyse_termes.py` : taux de détection à fausses alarmes égales. `termes_score.txt` : sa sortie. Contrôle : le score 0,7/0,3 redonne 0,563, 0,595, 0,636 et 0,708, comme `robustesse/tables/roc.csv`.
- `controles.txt` : relances de `robust.py`, comparaison des tables S5 et S6, valeur de référence, ordre de réparation sur les réseaux électriques.
