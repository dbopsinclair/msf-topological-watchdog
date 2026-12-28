# Chaîne complète et sélectivité : protocole écrit AVANT les calculs principaux (28/12/2026)

Origine : objections 3 et 2 de la critique de la v6. Les résultats de toutes les campagnes antérieures sont connus. Ce fichier et le code sont déposés sur la branche GitHub du projet avant le lancement ; ce n'est pas un préenregistrement dans un registre public.

**Essais préalables (graines jetables, 990 000 000 et plus).** Un flux par cellule, pour le temps de calcul et le bon fonctionnement des programmes. Ont été vus à cette occasion : quelques lignes du tableau des interventions (28 flux) et deux lignes du contrôle des paires (4 graphes). Aucun réglage n'a été changé ensuite. Avec les graines des campagnes antérieures, le programme redonne les statistiques et les F1 de la confirmation (3 flux) et les parts récupérées de la tâche de réparation (3 flux).

## A. Chaîne complète

**Question.** La v6 localise et répare à l'instant vrai de l'événement. Que reste-t-il quand l'instant est celui de l'alarme ?

**Flux.** Simulateur, réglages et sept régimes de la v6 : n = 500, quatre familles, 30 flux par cellule, soit 840 flux avec événement. Graines nouvelles, décalage 130 000 000 (calibrage à 11 pas : 140 000 000).

**Alarme.** Seuils fixés d'avance, par famille, sur les 240 flux séparés sans événement de la v5 (`raw/calibration_v5.npz`), sans aucune retouche. Cible principale : 0,1 dépassement pour 100 pas ; secondaires : 0,02 et 0,5. Le taux réalisé est publié à côté de la cible. Détecteurs : tous ceux du tableau 2 de la v6.

**Déroulement.**
- Fausse alarme : dépassement entre le pas 60 et t*-1.
- Règle principale : après une fausse alarme, la surveillance reprend. Règle secondaire (équation 5 de la v6) : elle s'arrête, et l'événement est perdu.
- Alarme utile : premier dépassement entre t* et t*+10. Au-delà, l'événement est manqué.
- À l'alarme, au pas τ, la localisation et la réparation comparent les graphes en τ-1 et τ, comme le schéma de la v6. **Un événement manqué compte pour 0** (F1 et part récupérée).
- Variante secondaire : comparaison avec le graphe de 11 pas plus tôt, toujours antérieur à l'événement. Ses seuils de localisation viennent de 20 flux séparés par famille (même cible que la v6 : 0,5 pour 100 pas).

**Mesures.**
- Cause : F1 contre les arêtes touchées, six régimes brusques (720 flux). Impact : F1 contre la différence entre la forêt en τ et celle du même pas sans événement ; descriptif.
- Réparation : part de l'efficacité perdue récupérée en τ, k = 20, quatre régimes de la v6 (480 flux). k = 5, 10, 40 : secondaires.
- Régime progressif : publié à part.
- Pertes décomposées : événements manqués, alarmes tardives.
- Coût des fausses alarmes : réparations dépensées avant t* et part des réparations utiles.

**Chaînes comparées** (détecteur, puis cause ; réparation).

| Chaîne | Détecteur | Cause | Réparation |
|---|---|---|---|
| MSF d'origine | score 0,7/0,3 | certificat complet | certificat |
| MSF renforcée | d_W ou nombre d'arêtes | arêtes sortantes | certificat |
| CAD | CAD | CAD | CAD |
| Arête par arête | plus grande variation | arêtes changées | plus grande variation |
| Somme absolue + tri direct | somme des variations absolues | arêtes changées | changées, moins chères d'abord |

La chaîne « renforcée » réunit les meilleurs éléments MSF connus de la v6 : c'est un choix favorable à la MSF. DeltaCon (ε fixe, DeltaCon-Attr étendu), l'intermédiarité et l'ordre au hasard sont publiés sans entrer dans la règle, ainsi que tous les croisements détecteur × localisateur.

**Règles de décision** (cible 0,1 ; comparaison à un pas).
1. Une chaîne MSF est favorable, pour la cause ou la réparation, si elle dépasse les trois chaînes sans forêt d'au moins 0,05 chacune, avec p < 0,05 (Wilcoxon apparié, Holm sur les 12 comparaisons).
2. L'hypothèse de l'instant connu est jugée **trompeuse** pour une chaîne si la valeur de bout en bout est inférieure d'au moins 0,05 à la valeur à l'instant vrai, avec p < 0,05 (Holm sur toutes les chaînes).

Intervalles : bootstrap sur les flux, 2 000 tirages, seuils tenus fixes.

## B. Sélectivité : même amplitude, arêtes critiques ou redondantes

**Question.** Un signal de la MSF réagit-il davantage à une panne qui compte qu'à une panne de même amplitude qui ne compte pas ? C'est ici que la forêt a une raison d'être utile : une somme de variations ne peut pas, par construction, faire cette différence.

**Paires.** Un flux = un graphe, un pas de dérive, puis chaque événement appliqué au même état (comme `robustesse/`). Les arêtes sont rangées par coût en t*, puis coupées en strates de 10 coûts voisins. Dans une strate tirée au hasard, l'arête **critique** a la plus forte intermédiarité (nombre de plus courts chemins), l'arête **redondante** la plus faible. Le choix n'utilise pas la forêt. Un événement touche une arête par strate, dans 1, 5 ou 20 strates, les mêmes pour les deux groupes.
- Suppression, ou hausse de coût de 0,2 ou 0,8 fois le coût médian, la même en valeur absolue pour les deux groupes.
- Quatre familles, n = 500, dérives faible et moyenne, 60 graphes par famille : 18 conditions de 240 paires.
- Réseaux case118 et case300, 60 répétitions, 1 ou 5 lignes : 24 conditions de 60 paires. Une seule topologie chacun.
- Graines nouvelles, décalage 150 000 000. Seuils : 0,5 dépassement pour 100 pas sur 40 flux séparés de 100 pas par cellule. Lecture au pas de l'événement.

**Contrôle des paires.** Écart de coût, perte réelle d'efficacité, part d'arêtes dans la forêt et de ponts sont publiés par groupe. Une condition où la perte des critiques ne dépasse pas celle des redondantes dans au moins 90 % des paires est signalée comme mal contrastée.

**Mesure.** J = taux de détection des critiques moins taux de détection des redondantes. Descriptif, sans seuil : probabilité que le signal soit plus fort pour la critique ; corrélation de Spearman avec la perte d'efficacité ; localisation de la cause par groupe.

**Règle de décision, par condition et par signal MSF (score, d_H, d_W).**
1. **Sélectif :** J ≥ 0,05, McNemar p < 0,05 (Holm sur toutes les conditions et les trois signaux).
2. **Plus sélectif que tous :** en plus, J dépasse d'au moins 0,05 celui de chacun des sept autres détecteurs (somme absolue, arête par arête, coût total, CAD, DeltaCon, DeltaCon à ε fixe, λ2), Wilcoxon p < 0,05 (Holm par détecteur, sur toutes les conditions et les trois signaux).
3. **Favorable :** en plus, au moins la moitié des pannes critiques sont détectées.

La variation de l'efficacité globale est calculée comme repère : elle mesure directement le critère et n'entre pas dans la règle.

## Limites connues d'avance
Pannes simulées. Intermédiarité et efficacité reposent toutes deux sur les plus courts chemins. CAD et DeltaCon réimplémentés. Une seule panne par flux. Réparations supposées immédiates et de même coût.

Tous les résultats sont publiés, favorables ou non.
