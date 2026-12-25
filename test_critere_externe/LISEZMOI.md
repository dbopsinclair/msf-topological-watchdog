# Test du critère externe : la MSF aide-t-elle à choisir quoi réparer ?

**Verdict selon la règle fixée d'avance : défavorable** (`tables/verdict.txt`).

## Constaté
480 flux nouveaux, budget principal k = 20. Part de l'efficacité perdue qui est récupérée (`tables/repair_summary.csv`, colonne `R_eff`, lignes k = 20) :

| Classement des arêtes | Part récupérée |
|---|---|
| Changées, par centralité | 0,467 |
| Changées, moins chères d'abord | 0,354 |
| **Certificat MSF** | **0,298** |
| DeltaCon-Attr (étendu) | 0,278 |
| CAD | 0,260 |
| Changées, ordre au hasard | 0,190 |
| Témoin arête par arête | 0,137 |

Comparaisons principales (`tables/repair_comparisons.csv`, lignes `R_eff`, k = 20, `primary` = True ; p de Holm < 0,001 pour les trois) :

| MSF contre | Différence moyenne [IC à 95 %] | Exigé |
|---|---|---|
| CAD | +0,038 [0,023 ; 0,051] | au moins +0,05 |
| Témoin arête par arête | +0,161 [0,146 ; 0,176] | au moins +0,05 |
| Changées, moins chères d'abord | -0,056 [-0,068 ; -0,045] | au moins +0,05 |

Critère secondaire (résistance, 438 flux restés connexes) : CAD 0,304, MSF 0,217.

## Déduit
- Le certificat contient une information utile, puisqu'il fait mieux que l'ordre au hasard.
- Cette information est plus faible que celle du simple coût des arêtes.

## Limites
Simulation seulement, un seul simulateur, événements forts, CAD et DeltaCon réimplémentés. Le critère de résistance est proche de la grandeur utilisée par CAD et peut l'avantager.

## Fichiers
- `PROTOCOLE.md` : écrit avant le calcul. Les ajouts techniques en fin de fichier datent d'après le contrôle du code sur 16 flux à part, et d'avant les 480 flux.
- `code/external.py` : calcul ; `code/analyze_external.py` : analyse. Le code réutilise celui de `test_lambda2_msf/`.
- `tables/` : résultats par flux, résumés, comparaisons, verdict.
