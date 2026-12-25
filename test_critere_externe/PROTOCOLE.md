# Critère externe d'utilité : protocole écrit AVANT tout calcul (22/12/2026)

## Question
Quand un événement a eu lieu, les arêtes désignées par la MSF aident-elles à choisir quoi réparer en premier, mieux que des méthodes plus simples ?

## Pourquoi ce critère
Le « surcoût de l'ancien réseau de coût minimal », évoqué au départ, est écarté : ajouter les arêtes entrantes du certificat à l'ancienne forêt redonne exactement la MSF optimale. La MSF gagnerait par construction. Le critère retenu ne fait intervenir aucune forêt.

**Critère principal : efficacité globale du réseau**, moyenne sur toutes les paires de nœuds de 1 / (coût du plus court chemin), avec 0 si la paire est déconnectée. Calcul sur le graphe complet.
**Critère secondaire : résistance effective moyenne** entre paires (capacité = 1/coût). Il est proche de la grandeur utilisée par CAD et peut donc l'avantager.

Part récupérée R(k) = (valeur après réparation de k arêtes - valeur après l'événement) / (valeur si tout est réparé - valeur après l'événement), au même instant t* et avec les mêmes fluctuations. Réparer une arête touchée lui rend son coût d'avant l'événement. Réparer une arête non touchée ne change rien et consomme du budget.

## Données
- Même simulateur, n = 500, quatre familles de graphes, 30 flux par cellule, graines nouvelles (décalage 60 000 000).
- Quatre régimes : panne d'arêtes, obstacle, ponts entre communautés, latence régionale, soit 480 flux.
- Exclus d'avance : pannes de nœud et de relais (réparer une arête n'y a pas de sens) et latence progressive (pas de saut à t*).
- Les arêtes sont désignées à t*, à partir des graphes en t*-1 et t* seulement. Le test porte sur la localisation, pas sur l'alarme.

## Méthodes, à budget k égal
1. **MSF** : arêtes sorties de la forêt (S-), classées par surcoût de remplacement = plus grand coût sur le chemin qui relie leurs extrémités dans la nouvelle forêt, moins leur coût en t*-1 (infini si déconnectées).
2. **CAD** : arêtes classées par score CAD.
3. **DeltaCon-Attr (étendu)** : arêtes modifiées classées par score d'affinité de leurs extrémités.
4. **Témoin arête par arête** : arêtes classées par |Δcoût| ; égalités (suppressions) départagées au hasard.
5. **Changées, moins chères d'abord** : arêtes dont |Δcoût| dépasse le seuil calibré, classées par coût croissant en t*-1. Témoin essentiel : une arête de la MSF est surtout une arête peu coûteuse.
6. **Changées, centralité** : mêmes arêtes, classées par centralité d'intermédiarité en t*-1. Référence forte, plus coûteuse.
7. **MSF filtrée** : arêtes de S- qui sont aussi dans l'ensemble des arêtes changées. Combine le témoin (cause) et la MSF (priorité).

Seuils repris de `test_lambda2_msf/tables/thresholds.json` (mode `far`), sans changement. Une méthode qui désigne moins de k arêtes en répare moins.

## Analyse
- Budgets k = 5, 10, 20, 40. **Budget principal : k = 20.**
- **Comparaisons principales** (critère principal, k = 20) : MSF contre CAD, contre le témoin arête par arête, contre « changées, moins chères d'abord ». Wilcoxon apparié bilatéral, correction de Holm sur les trois. IC à 95 % de la différence moyenne par bootstrap sur les flux.
- Tout le reste est exploratoire, y compris la MSF filtrée.

## Règle de décision
- **Favorable** : la MSF fait mieux que les trois comparateurs, avec p corrigé < 0,05 et une différence moyenne d'au moins 0,05 pour chacun.
- **Partiel** : ces conditions sont remplies contre CAD et le témoin arête par arête, mais pas contre « moins chères d'abord ». La MSF n'apporte alors rien de plus qu'un tri par coût.
- **Défavorable** : tout autre cas.

## Limites connues d'avance
Simulation seulement ; événements forts par rapport au bruit ; CAD et DeltaCon réimplémentés ; 30 flux par cellule.

---
## Ajouts techniques, écrits après le contrôle du code (16 flux à part) et AVANT le calcul des 480 flux
Seuls le temps de calcul, la validité des mesures et le nombre d'arêtes désignées ont été regardés, pas les comparaisons.
- Témoin exploratoire ajouté : arêtes changées, dans un ordre au hasard.
- La résistance effective n'est pas définie si l'événement déconnecte le graphe : ces flux sont exclus du critère secondaire.
