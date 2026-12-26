# Compléments pour la v5 : protocole écrit AVANT le calcul (23/12/2026)

Origine : rapport d'évaluation de la v3 (remarques F01, F06, F07, F09). Les résultats des campagnes précédentes sont connus : les parties B et C réanalysent les 840 événements de la campagne de confirmation. Seuls les flux de calibrage (partie A) sont nouveaux.

## A. Seuils fixés sur des flux séparés (F06)
- 60 flux sans événement par famille de graphes, graines nouvelles (décalage 110 000 000), mêmes réglages que la campagne (n = 500, 600 pas, pas 60 à 600).
- Pour chaque statistique, seuil visant 0,1 dépassement pour 100 pas sur ces flux (points secondaires : 0,02 et 0,5), puis application sans retouche à la campagne de confirmation.
- Publié : taux de détection, taux de fausses alarmes réellement obtenu, intervalle bootstrap qui rééchantillonne à la fois les flux de calibrage (le seuil est recalculé) et les flux avec événement.

## B. Statistique cumulée, CUSUM (F01)
- C(t) = max(0, C(t-1) + z(t) - k), z = statistique centrée et réduite avec la moyenne et l'écart type des flux de calibrage de la famille, départ à 0 au pas 60, remise à 0 après chaque alarme. k = 0,5 (principal) ; 0,25 et 1 en sensibilité.
- Appliquée à d_H (principal), d_W, score MSF, et par équité à CAD, à la somme des variations absolues et au coût total.
- Seuil : même taux d'alarmes pour 100 pas sans événement que les autres (0,1), sur les flux d'évaluation comme au tableau 2, puis sur les flux séparés.
- **Règle :** la conclusion sur la détection change si un CUSUM de la MSF détecte plus que CAD ou plus que la somme des variations absolues (sans cumul), avec p de McNemar corrigé (Holm) < 0,05.

## C. Délai (F07)
Au seuil commun (0,1), premier dépassement entre t* et t*+10, moins t*. Publié par méthode et par régime : part détectée à t*, délai moyen et médian des événements détectés, et délai moyen en comptant 11 pour un événement manqué, avec intervalle bootstrap.

## D. Égalités dans le contrôle arête par arête en réparation (F09)
Constat avant calcul : dans `external.py`, les égalités sont déjà départagées au hasard (vecteur `tie`), avec un seul tirage par flux. Nouveau : 20 tirages par flux, mêmes 480 flux, k = 20, pour ce contrôle et pour l'ordre au hasard des arêtes modifiées. Le classement du certificat ne dépend pas de ces tirages, sauf égalités de rang.

Tous les résultats sont publiés, favorables ou non.
