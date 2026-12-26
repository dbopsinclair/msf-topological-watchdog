# Robustesse et comparaison à fausses alarmes égales (22/12/2026)

**Résultat : dans les 108 conditions testées, la forêt minimale (MSF) ne satisfait la règle fixée d'avance ni pour la cause, ni pour la réparation.**
Le protocole et les règles sont dans `PROTOCOLE.md`, écrit avant le calcul principal (sans dépôt public horodaté).

## Constaté
| Question | Résultat | Source (`tables/`) |
|---|---|---|
| Détection à 0,1 fausse alarme pour 100 pas | CAD 0,965 ; DeltaCon à ε fixe 0,952 ; comparaison arête par arête 0,919 ; score MSF ou nombre d'arêtes 0,881 ; DeltaCon 0,874 ; alarme combinée 0,831 ; λ2 0,625 ; score MSF seul 0,595 | `roc.csv`, `roc_mcnemar.csv` |
| Score de référence sur la cause (720 flux) | 0,282 pour un certificat sans dérive ; 0,246 observé ; 0,301 avec les arêtes sortantes seules | `cause_reference.csv` |
| Cause, 108 conditions | Comparaison arête par arête meilleure partout, de 0,05 à 0,77 de F1 | `cause_comparisons.csv` |
| Réparation, contre « moins chères d'abord » | MSF moins bonne dans 75 conditions, meilleure dans 14 (dont 4 d'au moins 0,05) | `repair_comparisons.csv` |
| Réparation, contre CAD | MSF meilleure dans 31, moins bonne dans 28 | `repair_comparisons.csv` |
| Réseaux électriques, panne d'une seule ligne | Forêt inchangée dans 35 %, 27 % et 21 % des cas (118, 300, 1 354 nœuds) | `n1.csv` |
| Accidents routiers, MSF moins témoin (AUC) | −0,028 ; intervalle par jour [−0,060 ; 0,001] | `road_paired_by_day.csv` |

## Déduit
- Le score faible sur la cause vient surtout de la densité du graphe : la MSF ne voit que les arêtes touchées qui sont dans la forêt.
- Elle indique mieux la cause sur les réseaux peu denses, sans dépasser la comparaison directe des coûts.

## Limites
- Les topologies électriques sont réalistes (MATPOWER), mais **les pannes sont simulées**.
- CAD et DeltaCon sont réimplémentés.
- La détection à fausses alarmes égales réanalyse des flux déjà connus : ce n'est pas une confirmation.
- Les intervalles routiers par jour reposent sur 12 jours seulement.

## Relancer
Copier `two_stage.py`, `experiments_watchdog_revised.py` et `cfg.json` de `test_lambda2_msf/code/` à côté de `robust.py`, puis `pip install matpower`.
```
python robust.py cal   sortie/
python robust.py event sortie/
python robust.py n1    sortie/
python analyze_robust.py sortie/ tables/
```
`resultats_bruts.tar.gz` contient les sorties brutes de ces trois étapes. `roc.py` et `ceiling.py` utilisent les résultats de la campagne de confirmation ; `case_day.py` et `day_bootstrap.py` ceux de `test_donnees_reelles/`.
