# Témoins sans graphe, termes du score MSF, événements compensés (23/12/2026)

**Résultat : aucun signal de la MSF ne dépasse la somme des variations absolues de coût, dans aucune des 36 conditions nouvelles.**

## Constaté
| Question | Résultat | Source (`tables/`) |
|---|---|---|
| Détection à 0,1 fausse alarme pour 100 pas, 840 événements | coût total 0,998 ; CAD 0,965 ; coût de la forêt d_W 0,794 ; score MSF 0,595 ; renouvellement d_H 0,573 | `roc_terms.csv` |
| d_W avec le nombre d'arêtes, contre CAD | 0,963 contre 0,965, non distinguables (p corrigé = 0,84) | `roc_terms_tests.csv` |
| Hausses et baisses compensées (24 conditions) | coût total : au plus 0,01 ; somme des variations absolues : 0,24 à 1,00 | `detection.csv` |
| Règle fixée d'avance, détection et cause | 0 condition favorable sur 36 | `detection_tests.csv`, `cause_tests.csv` |
| Certificat trié par coût, 108 conditions de robustesse | règle jamais satisfaite | `repair_certificate_by_cost.csv` |

## Déduit
La forêt garde une information que le coût total perd quand les variations se compensent, mais une somme sans signe, tout aussi simple, en garde davantage.

## Limites
La comparaison des 840 événements réanalyse des flux connus. Les événements compensés sont simulés, à 500 nœuds, lus au seul pas de l'événement. DeltaCon à ε fixe a été retiré (voir l'écart au protocole).
