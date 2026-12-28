# Test sur données réelles, reprise avec TraffiDent version 8 (28/12/2026)

Remplace le test du 22/12 (`LISEZMOI.md`, trafic de la version 5), dont les fichiers sont conservés. Tableaux : `tables_v8/`. Protocole : `code/PROTOCOLE.md`, amendement 2, écrit avant les calculs.

## 1. Données (constaté)

- **Version courante : 8.** L'adresse de téléchargement sans numéro mène au même fichier que la version 8 ; la version 9 n'existe pas (erreur 404).
- **2023 est corrigé.** Pour les 12 mois, 100 % des voies principales et 0 % des bretelles ont une vitesse (`tables_v8/alignment_by_month.txt`).
- **2022 et 2024 ne sont plus réduits à un jour par mois.** Les 12 mois de 2024 et janvier 2022 ont tous leurs jours remplis. Je n'ai pas contrôlé les autres mois de 2022.
- **Annonce des auteurs :** le ticket 13 du dépôt officiel confirme l'erreur d'ordre de 2023 et sa correction (10 juillet 2026). Il ne cite pas de numéro de version. Je n'ai pas pu confirmer le message du 9 décembre.
- **Précision sur l'ancien test :** le trafic venait de la version 5, mais la table des capteurs avait été téléchargée à part, dans la version 8. Les fichiers d'incidents et `node_order.npy` sont identiques dans les deux versions.
- **Contrôle sans graphe** (`event_study.csv`, février et août) : 0,5 à 2 miles en amont, l'écart de vitesse passe de -1,28 mph (5 min avant) à -5,26 mph (30 min après) en 2024, et de -1,22 à -5,20 mph en 2023.

## 2. Résultats (constaté)

Graphe routier, tous les accidents. IC à 95 % par bootstrap sur les jours.

**Détection, AUC** (`B_2024/`, `B_2023/`, `A_2023_D4/`, fichiers `detection.csv`)

| Méthode | Ancien test (12 jours de 2024, 559 cas) | 2024 (182 jours, 1 674 cas) | 2023 (181 jours, 1 675 cas) | Plan initial (2023, district 4, 577 cas) |
|---|---|---|---|---|
| Score MSF | 0,619 | 0,594 [0,576 ; 0,611] | 0,603 [0,587 ; 0,621] | 0,637 |
| λ2 (= λ2 ou EdgeCount) | 0,621 | 0,598 [0,581 ; 0,615] | 0,600 [0,583 ; 0,620] | 0,646 |
| CAD | 0,606 | 0,604 [0,589 ; 0,618] | 0,606 [0,593 ; 0,621] | 0,624 |
| DeltaCon | 0,597 | 0,588 [0,571 ; 0,603] | 0,588 [0,573 ; 0,605] | 0,612 |
| Coût moyen | 0,612 | 0,585 [0,569 ; 0,601] | 0,594 [0,576 ; 0,613] | 0,630 |
| EdgeDiff (arête par arête) | 0,648 | 0,636 [0,619 ; 0,654] | 0,640 [0,623 ; 0,657] | 0,661 |

**Comparaisons principales fixées d'avance** (`differences.csv`)

| Différence d'AUC | 2024 | 2023 | Plan initial |
|---|---|---|---|
| MSF - EdgeDiff | -0,042 [-0,051 ; -0,033] | -0,038 [-0,050 ; -0,025] | -0,024 [-0,041 ; -0,007] |
| MSF - λ2 | -0,004 [-0,015 ; 0,007] | 0,002 [-0,010 ; 0,015] | -0,009 [-0,024 ; 0,007] |

**Localisation, à nombre d'arêtes égal, quand le certificat n'est pas vide** (`localization.csv`)

| Méthode | 2024 (381 cas) : touche / précision | 2023 (411 cas) : touche / précision |
|---|---|---|
| MSF | 0,378 / 0,187 | 0,382 / 0,175 |
| CAD | 0,483 / 0,253 | 0,455 / 0,235 |
| DeltaCon | 0,336 / 0,202 | 0,345 / 0,198 |
| EdgeDiff | 0,543 / 0,272 | 0,564 / 0,256 |
| Hasard | 0,379 / 0,126 | 0,364 / 0,121 |

- MSF moins CAD, précision : -0,067 [-0,106 ; -0,027] en 2024 et -0,060 [-0,103 ; -0,015] en 2023. L'ancien test ne permettait pas de conclure sur ce point.
- La précision de la MSF dépasse le hasard (+0,061 [0,034 ; 0,088] en 2024), mais pas sa probabilité de toucher l'incident (-0,001 [-0,042 ; 0,039]).
- Graphe des voisins : le certificat touche moins souvent que des arêtes au hasard (0,573 contre 0,679 en 2024 ; 0,544 contre 0,663 en 2023), avec une précision un peu supérieure (0,271 contre 0,235 ; 0,258 contre 0,227).

**Couverture** (`chain.csv`, graphe routier)

| | 2024 | 2023 |
|---|---|---|
| Certificat vide | 1 293 sur 1 674 (77,2 %) | 1 264 sur 1 675 (75,5 %) |
| Sous-graphe sans aucun cycle | 888 (53,0 %) | 847 (50,6 %) |
| Certificat qui touche l'incident, vide = échec | 8,6 % [7,3 ; 10,0] | 9,4 % [8,0 ; 10,8] |

**Chaîne complète, à l'instant réel de l'alarme λ2** (`chain.csv`, graphe routier)

| | 2024 | 2023 |
|---|---|---|
| Accidents avec alarme | 313 (18,7 %) | 308 (18,4 %) |
| Alarme et certificat non vide | 24 | 33 |
| Alarme et certificat qui touche l'incident | 8 (0,5 %) | 9 (0,5 %) |
| Alarme et arête de plus grande variation qui touche | 237 (14,2 %) | 225 (13,4 %) |

Les fausses alarmes de λ2 sont de 6,1 % (2024) et 5,2 % (2023) des fenêtres témoins, pour une cible de 5 %.

## 3. Interprétation (déduit)

- La conclusion défavorable de l'ancien test tient, avec trois fois plus de cas et sur deux années séparées.
- Elle est même un peu plus nette : la MSF est maintenant aussi inférieure à CAD pour la précision de localisation.
- La chaîne λ2 puis MSF n'est pas utilisable sur ces réseaux routiers : l'alarme arrive presque toujours à un pas où la forêt ne change pas.
- Un certificat loin de l'incident n'est pas forcément faux, car il décrit un impact topologique. Ce test ne valide pas cet impact, faute de vérité terrain indépendante.

## 4. Limites

- L'amendement 2 a été écrit en connaissant les anciens résultats de 2024. L'année 2023 n'avait encore donné aucun résultat exploitable : c'est la confirmation la plus propre.
- Le plan initial (district 4) recoupe en partie l'analyse 2023 : ce n'est pas une troisième confirmation indépendante.
- Seules les deux comparaisons principales étaient fixées d'avance. Les autres ne sont pas corrigées pour la multiplicité.
- L'effet des accidents est faible : toutes les AUC de l'analyse principale sont inférieures à 0,65.
- Le sous-groupe « visible » est défini par la vitesse et favorise les méthodes fondées sur la vitesse.
- L'heure des accidents est déclarée. CAD et DeltaCon sont des réimplémentations, comparées aux valeurs publiées dans `validation_cad_deltacon/`. DeltaCon suit ici la formule imprimée, pas le coefficient des auteurs.

## 5. Relancer

Depuis un dossier de travail contenant `data/`, `v8/` et une copie de `code/`, avec la variable `TWO_STAGE` pointant vers `test_lambda2_msf/code`. `SIGNED` est l'adresse temporaire vers laquelle Kaggle redirige `https://www.kaggle.com/api/v1/datasets/download/gpxlcj/xtraffic?datasetVersionNumber=8`.

    SIGNED=... python code/zipget.py data node_order.npy sensor_meta_feature.csv incidents_y2023.csv incidents_y2024.csv
    SIGNED=... bash code/get_v8.sh 2024 01        # un appel par mois
    python code/event_study_v8.py data v8 event_study.csv 2023-02 2023-08 2024-02 2024-08
    python code/real_test_v8.py data v8 B_2024 --pairs 2024:1-2,2024:3-4,2024:5-6,2024:7-8,2024:9-10,2024:11-12
    python code/real_test_v8.py data v8 A_2023_D4 --pairs 2023:1-2 --district 4 --cal-cases 600 --test-cases 600
    python code/analyze_v8.py B_2024

Les données brutes ne sont pas copiées ici (licence non commerciale, volume). `analyze_v8.py` peut être relancé sur une copie de chaque sous-dossier de `tables_v8/` ; `scripts/rebuild_tables.py` le fait.
