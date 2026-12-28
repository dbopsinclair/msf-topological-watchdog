# Protocole, écrit AVANT d'avoir vu les données de trafic XTraffic/TraffiDent (22/12/2026)

**Question.** Autour d'un incident routier réel, l'alarme puis le certificat MSF signalent-ils l'incident mieux que CAD, DeltaCon et des témoins simples ?

**Données.** Incidents, capteurs et vitesses à 5 min de 2023, district PeMS 4 (baie de San Francisco), stations « Mainline ».

**Graphe.** Topologie fixe, un nœud par station et par sens.
- `road` (principal) : stations consécutives d'une même autoroute et d'un même sens (écart <= 5 miles), plus la station la plus proche de chaque autre autoroute à moins de 1 km.
- `knn` (secondaire) : 6 plus proches voisins, sans lier les deux sens d'une même autoroute (règle de l'annexe A.6 du papier de données).

**Poids.** Temps de parcours = distance / vitesse moyenne des deux stations, divisé par l'effet habituel du créneau (médiane par station, heure et type de jour, calculée sur le mois de calibration seulement). Vitesse bornée à [3, 85] mph. Trou : dernière valeur (<= 15 min), sinon valeur habituelle.

**Fenêtres.** Sous-graphe local : stations à moins de 5 km de l'incident, composante contenant la station la plus proche. Un graphe régional entier serait presque toujours « en incident ».
- Cas : accident, durée >= 30 min, station du même sens à <= 0,5 mile, aucun autre incident local dans l'heure précédente.
- Témoins : même lieu, même jour de semaine et même heure, une à trois semaines avant ou après, sans incident local de t-60 à t+30 min.
- Score d'une fenêtre : maximum des scores entre instantanés consécutifs, de t0 à t0+30 min.

**Séparation.** Profil habituel et seuils sur un mois ; évaluation sur un autre mois.

**Mesures.**
1. Détection : AUC cas contre témoins ; sensibilité au seuil laissant 5 % de fenêtres témoins de calibration en alarme. IC par bootstrap groupé par incident.
2. Localisation : part des cas où une arête désignée touche une station à <= 1 mile de l'incident (même autoroute, même sens), précision, et comparaison à nombre d'arêtes égal à celui du certificat MSF, plus tirage au hasard.
3. Sous-groupe « incident visible » : la vitesse à la station la plus proche tombe sous 70 % de l'habituel dans les 30 min, sans l'être dans les 15 min précédentes. Défini sans la MSF, mais il favorise les méthodes fondées sur la vitesse.

**Limites connues d'avance.** EdgeCount vaut toujours 0 (aucune arête ne disparaît), donc « λ2 ou EdgeCount » = λ2. L'heure des incidents est déclarée, pas mesurée. CAD et DeltaCon sont des réimplémentations.

---
# Amendement 1 (22/12/2026), écrit APRÈS l'échec sur 2023 et AVANT tout calcul sur 2022/2024

**Raison.** Dans les fichiers de trafic 2023, les colonnes ne correspondent pas à `node_order.npy` : la part de capteurs avec vitesse est la même pour les bretelles et les voies principales (0,62 et 0,63), alors que les bretelles n'ont pas de vitesse. Dans le fichier de janvier 2024, la correspondance est correcte (1,00 pour les voies principales, 0,00 pour les bretelles). Mais 2022 et 2024 n'ont qu'un jour rempli par mois (le jour j du mois j).

**Changements imposés par ces données.**
- Calibration et profil habituel : 12 jours de 2022. Évaluation : 12 jours de 2024.
- Tous les districts, pour garder assez de cas ; tirage au hasard de 600 cas au plus par année.
- Témoins : même lieu et même heure, autres jours remplis de la même année et du même type (ouvré ; week-end ou férié, 1er janvier et 11 novembre compris).
- Profil habituel : médiane 2022 par station, type de jour et heure (fenêtre de ±10 min, au lieu de ±5 min, car il y a moins de jours).

**Contrôle préalable ajouté.** Étude d'événement sans graphe : les vitesses baissent-elles autour de l'incident ? Si non, le test n'est pas interprétable.

**Inchangé.** Graphes, poids, seuils, rayon, fenêtre, mesures, sous-groupe visible.

---
# Amendement 2 (28/12/2026), écrit APRÈS le contrôle des fichiers de la version 8 et AVANT tout calcul de méthode sur cette version

**Raison.** La version 8 de l'archive corrige les données. Sur quatre mois contrôlés (janvier 2022, janvier et février 2023, janvier 2024), 97 à 100 % des voies principales et 0 % des bretelles ont une vitesse, et tous les jours sont remplis. Les anciens résultats (version 5, 12 jours de 2024) sont déjà connus au moment où j'écris ceci.

**Deux analyses.**
- **A. Plan initial, tel quel :** 2023, district 4, calibration en janvier, évaluation en février, 600 cas au plus par mois.
- **B. Analyse principale :** tous les districts, six paires de mois consécutifs (janvier-février, mars-avril, ..., novembre-décembre). Le premier mois sert au profil habituel et aux seuils, le second à l'évaluation. 200 cas de calibration et 300 cas d'évaluation au plus par paire, tirés au hasard. Faite sur 2024, puis répétée séparément sur 2023.

**Témoins.** Retour à la règle initiale : même lieu, même heure, une à trois semaines avant ou après, dans le même mois, quatre témoins au plus.

**Comparaisons principales, fixées d'avance.** Graphe `road`, tous les accidents, différence d'AUC : score MSF moins EdgeDiff, et score MSF moins λ2. Les autres comparaisons sont secondaires.

**Intervalles de confiance.** Bootstrap par jour d'accident (et non par accident), car les accidents d'un même jour sont liés.

**Mesures ajoutées.**
- Part de tous les accidents où le certificat touche l'incident, un certificat vide comptant comme un échec.
- Chaîne complète : au premier pas où λ2 dépasse son seuil, le certificat MSF de ce pas touche-t-il l'incident ? Comparaison avec l'unique arête de plus grande variation de coût au même pas, et avec une arête tirée au hasard.

**Contrôles.** Alignement de chaque mois utilisé (vitesse par type de voie) et étude d'événement sans graphe.

**Inchangé.** Graphes, poids, rayon, fenêtre, scores, définition d'un accident (30 min ou plus), sous-groupe visible, code des méthodes.
