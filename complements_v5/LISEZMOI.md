# Compléments de la v5 (23/12/2026)

Quatre contrôles demandés par le rapport sur la v3. Le protocole (`PROTOCOLE.md`) a été écrit avant leur exécution, mais après les résultats des campagnes.

| Contrôle | Résultat | Fichier |
|---|---|---|
| Seuils fixés sur 240 flux séparés (F06) | Taux de détection changés de 0,01 au plus : CAD 0,963, d_W 0,798, score 0,590, d_H 0,563 | `tables/detection_thresholds_cusum.csv` |
| CUSUM (F01) | Règle non satisfaite. CUSUM de d_H 0,074, de d_W 0,723, sous CAD (0,965) et la somme absolue (0,998) | `tables/cusum_tests.csv` |
| Délai (F07) | Événements brusques : détection presque toujours au pas même. Régime progressif : somme absolue 0,20 pas, d_W 2,92, CAD 3,01, d_H 10,27 (événement manqué = 11 pas) | `tables/delay.csv` |
| Égalités en réparation (F09) | 20 tirages : 0,137 pour le contrôle arête par arête, 0,189 pour l'ordre au hasard. L'écart ne vient pas des égalités | `tables/repair_ties_summary.csv` |

**Résultat favorable à la MSF :** en régime progressif, la CUSUM de d_W détecte 0,883 des 120 événements, contre 0,758 pour CAD. La somme absolue en détecte 0,983 sans cumul.

`tables/rgg_skew.csv` explique l'écart entre l'intervalle et le test sur les graphes RGG (F08). C'est un calcul descriptif, non prévu au protocole.

## Limites
- Les parties CUSUM et délai réanalysent des flux dont les autres résultats étaient connus.
- La CUSUM suppose un niveau stable. Sa remise à zéro après chaque alarme est un choix.
- Contrôle fait : avec les seuils d'origine, le programme redonne les dix taux du tableau 2 recalculés ici.

## Refaire
Mettre dans un même dossier les programmes de `test_lambda2_msf/code/`, `temoin_somme_couts/code/` et `code/`, puis :
```
python calibration.py calibration_v5.npz 60            # environ 20 minutes sur 4 cœurs
python score_terms.py confirm confirm.npz
python analyze_v5.py calibration_v5.npz confirm.npz confirm tables
python ties.py thresholds.json repair_ties.csv
python ties_summary.py repair_ties.csv repair_runs.csv repair_ties_summary.csv
python rgg_skew.py repair_runs.csv rgg_skew.csv
```
Les flux de calibrage sont dans l'archive (`raw/calibration_v5.npz`).
