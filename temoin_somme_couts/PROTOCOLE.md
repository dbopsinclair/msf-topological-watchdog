# Témoins sans graphe et événements qui se compensent : protocole écrit AVANT le calcul de la partie B (23/12/2026)

## A. Réanalyse (résultats déjà connus par la relecture de la v3)
Sur les 840 événements des deux campagnes, à fausses alarmes égales : d_H seul, d_W seul, score 0,7/0,3, variation de la somme de tous les coûts, et un second témoin, la somme des variations absolues arête par arête. Ce n'est pas une confirmation.

## B. Nouvelle simulation, graines nouvelles (décalage 90 000 000)
**Question :** la somme des coûts détecte-t-elle encore quand hausses et baisses se compensent, et la MSF apporte-t-elle alors quelque chose ? Baisses de coût et ajouts d'arêtes, jamais testés, sont inclus.
- n = 500, quatre familles, 30 graphes par famille et par dérive (faible, moyenne, forte, comme dans `robustesse/`). Lecture au pas de l'événement. Seuils : 0,5 dépassement pour 100 pas, 20 flux séparés de 100 pas par famille et dérive.
- **Compensé :** 8 % des arêtes, au hasard ou dans une région. Une moitié tirée au hasard est multipliée par m ; l'autre par le facteur commun qui laisse la somme des coûts de base inchangée. m = 1,05 ; 1,1 ; 1,2 ; 1,4.
- **Baisses :** région de 8 % des arêtes, coûts divisés par 1,2 ou 1,8.
- **Ajouts :** 2 ou 8 % des arêtes, tirées au hasard, absentes avant l'événement et présentes après.
- **Détecteurs :** score MSF, d_H, d_W, somme des coûts, somme des variations absolues, comparaison arête par arête, CAD, DeltaCon (deux variantes), λ2, nombre d'arêtes. Une arête ajoutée ou retirée compte pour une variation infinie dans la comparaison arête par arête et pour son coût dans la somme des variations absolues.
- **Localisation (cause) :** certificat, arêtes sortantes, arêtes entrantes, comparaison arête par arête au même nombre d'arêtes.

## Règle de décision, par condition (120 événements, familles réunies)
- La MSF apporte quelque chose en détection si le meilleur de ses trois signaux (score, d_H, d_W) détecte au moins 0,05 de plus que la somme des variations absolues, avec p de McNemar corrigé (Holm sur toutes les conditions et les trois signaux) < 0,05.
- Pour la cause : certificat supérieur d'au moins 0,05 de F1 à la comparaison arête par arête au même nombre d'arêtes, Wilcoxon corrigé < 0,05.
- Toutes les conditions sont publiées.

## Écart au protocole (ajouté après l'arrêt du premier lancement, avant d'avoir vu un résultat)
Le premier lancement s'est arrêté sur une erreur de calcul : avec ε fixé au départ, la matrice de DeltaCon n'est plus définie positive quand des coûts baissent fortement (les capacités dépassent celles qui ont servi à fixer ε). La variante « ε fixe » est donc retirée de la partie B. Rien d'autre ne change.
