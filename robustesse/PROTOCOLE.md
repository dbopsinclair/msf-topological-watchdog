# Robustesse et comparaison à fausses alarmes égales : protocole écrit AVANT le calcul principal (22/12/2026)

Avant ce texte, seuls des essais à graines jetables ont tourné (graines 990 000 000 et plus, un flux par cellule). Je n'en ai regardé que le temps de calcul, les tailles et les contrôles d'exactitude. Ce fichier n'est pas un préenregistrement : il n'a pas de dépôt public horodaté. Les campagnes antérieures étaient connues.

## A. Détection à fausses alarmes égales
- **Données :** les 960 flux de la campagne de confirmation, déjà calculés. Leurs résultats aux deux seuils sont connus : cette analyse est donc une réanalyse, pas une confirmation.
- **Mesure :** pour chaque méthode et chaque famille de graphes, le seuil donne le même taux de dépassement sur les pas sans événement (pas 60 à t*-1 des flux avec événement et pas 60 à 600 des flux sans événement). Détection = au moins un dépassement entre t* et t*+10. Une alarme antérieure n'annule pas la détection, son coût étant déjà compté dans l'abscisse.
- **Point principal :** 0,1 dépassement pour 100 pas. Points secondaires : 0,5 et 0,02.
- **Équité :** le nombre d'arêtes ne varie jamais sans événement dans ce simulateur. Chaque statistique est donc aussi évaluée avec lui (« ou nombre d'arêtes »), pas seulement λ2.
- **Tests :** McNemar exact apparié contre l'alarme combinée, correction de Holm par point.

## B. Plafond du score sur la cause
Référence calculée par flux : F1 du certificat parfait (sans dérive), soit 2a/(2a+p), avec p = nombre d'arêtes touchées et a = nombre d'arêtes touchées dans la forêt juste avant l'événement. On compare le score observé à cette référence.

## C. Robustesse (`code/robust.py`)
- **Graines nouvelles** (décalage 70 000 000). Bruit tiré de sa loi stationnaire. Un flux = un graphe, un pas de dérive, puis chaque événement appliqué séparément au même état.
- **Bloc « force » :** n = 500, quatre familles, 30 graphes par cellule, trois dérives : faible (10 % des arêtes, σ = 0,02), moyenne (100 %, 0,02), forte (100 %, 0,05).
  - Coûts (latence régionale, ponts entre communautés ; jusqu'à 8 % des arêtes) : facteur 1,05 ; 1,1 ; 1,2 ; 1,4 ; 1,8.
  - Suppressions (pannes au hasard, obstacle) : 0,5 ; 1 ; 2 ; 4 ; 8 % des arêtes.
- **Bloc « taille » :** n = 250, 1 000, 2 000 (30, 30 et 20 graphes par cellule), dérive faible, quatre régimes à la force d'origine.
- **Bloc « réseaux électriques » :** topologies de test case118 et case300 (IEEE) et case1354pegase, fichiers de MATPOWER. Coût = réactance de la ligne / médiane. Dérive faible et moyenne, σ proportionnel au coût. Événements : 2 et 8 % des lignes, au hasard ou autour d'un nœud ; coûts × 1,2 et × 1,8 autour d'un nœud. En plus, panne de chaque ligne une à une. **Topologies réalistes, mais pannes simulées : ce ne sont pas des pannes documentées.**
- **Seuils :** 0,5 dépassement pour 100 pas, estimés par cellule sur des flux séparés sans événement. Détection au pas t* seulement.
- **Localisation :** certificat, arêtes sortantes seules, CAD, témoin arête par arête ; ces deux derniers aussi à nombre d'arêtes égal à celui du certificat.
- **Réparation :** même critère d'efficacité. Budget k = p/8 arrondi (20 arêtes pour 160 touchées, comme dans le premier test). Au-delà de 1 000 nœuds, efficacité estimée depuis 500 nœuds sources.

## D. Règles de décision, par condition (les familles de graphes d'une condition sont réunies)
- **Cause :** favorable si le certificat dépasse le témoin à taille égale d'au moins 0,05 de F1, avec p corrigé < 0,05.
- **Réparation :** favorable si le certificat dépasse CAD, le témoin et « changées, moins chères d'abord » d'au moins 0,05 chacun, avec p corrigé < 0,05. C'est la règle du premier test.
- Wilcoxon apparié, Holm sur toutes les conditions d'un même bloc et d'une même comparaison. **Toutes les conditions sont publiées, favorables ou non.**
