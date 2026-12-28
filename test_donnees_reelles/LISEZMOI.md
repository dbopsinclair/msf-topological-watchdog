# Test sur données réelles : XTraffic / TraffiDent (22/12/2026)

> **Remplacé le 28/12/2026** par `LISEZMOI_v8.md` : la version 8 des données corrige 2023 et complète 2022 et 2024. Ce qui suit vaut pour la version 5 seulement et n'est plus utilisé dans l'article.

## 1. Ce qui est constaté

**Données utilisables.** Archive Kaggle version 5, CC BY-NC 4.0, 9,962 Go (`xtraffic-metadata.json` du dépôt XAITraffic/XTraffic).
- **2023 est inutilisable tel quel.** Rangées selon `node_order.npy`, 62 % des bretelles d'accès et 63 % des voies principales ont une vitesse, avec des débits médians voisins (94 et 91). Les colonnes ne correspondent donc pas aux capteurs annoncés (`tables_2023_non_alignees/alignment_by_type_2023.txt`). Cinq autres ordres essayés échouent aussi.
- **2022 et 2024 sont utilisables, mais n'ont qu'un jour rempli par mois** (1er janvier, 2 février, etc.). En janvier 2024 : vitesse pour 100 % des voies principales, 0 % des bretelles (`alignment_2024_vs_2023.txt`, même dossier).

**Contrôle sans graphe** (`event_study.csv`, 9 052 accidents). Dans les 0,5 à 2 miles en amont, l'écart de vitesse à l'habituel passe de -1,43 mph (5 min avant) à -5,33 mph (30 min après) pour les accidents de 30 min ou plus. Les incidents laissent donc une trace mesurable, mais faible en moyenne.

**Détection** (`detection.csv`, 2024, seuils fixés sur 2022 ; graphe routier : 559 accidents, 1 796 fenêtres témoins)

| Méthode | AUC, tous | AUC, 62 accidents visibles | Sensibilité, tous | Fausses alarmes, tous |
|---|---|---|---|---|
| Score MSF | 0,619 | 0,801 | 0,177 | 0,071 |
| λ2 (= λ2 ou EdgeCount) | 0,621 | 0,843 | 0,197 | 0,071 |
| CAD | 0,606 | 0,749 | 0,138 | 0,047 |
| DeltaCon | 0,597 | 0,715 | 0,093 | 0,052 |
| Coût moyen | 0,612 | 0,825 | 0,179 | 0,059 |
| Témoin : plus grand écart de coût d'une arête | 0,648 | 0,883 | 0,200 | 0,056 |
| EdgeCount | 0,500 | 0,500 | 0 | 0 |

- MSF moins témoin simple : -0,028 [-0,046 ; -0,010]. MSF moins λ2 : -0,002 [-0,021 ; 0,016]. MSF moins CAD : 0,014 [-0,011 ; 0,039] (`paired_differences.csv`, lignes `road`, `all`, `AUC`).
- Le graphe des 6 plus proches voisins donne le même classement en tête : témoin 0,647, λ2 0,609, MSF 0,604.

**Localisation** (`localization.csv` ; à nombre d'arêtes égal à celui du certificat MSF, seulement quand il n'est pas vide)

| | Routier (142 cas) : touche l'incident | Précision | Voisins (388 cas) : touche l'incident | Précision |
|---|---|---|---|---|
| MSF | 0,408 | 0,206 | 0,541 | 0,237 |
| CAD | 0,486 | 0,253 | 0,572 | 0,281 |
| DeltaCon | 0,303 | 0,175 | 0,433 | 0,260 |
| Témoin simple | 0,528 | 0,260 | 0,696 | 0,397 |
| Hasard | 0,372 | 0,122 | 0,674 | 0,215 |

- Sur le graphe routier, le certificat MSF est vide dans 417 cas sur 559. Dans 287 cas, le sous-graphe n'a aucun cycle : la MSF ne peut alors pas changer.
- Chaîne complète λ2 puis MSF, graphe routier : 110 alarmes, dont 31 avec certificat non vide, dont 9 où il touche l'incident (sortie de `paired.py`).

## 2. Ce qui est déduit

- Ces données ne montrent aucun avantage de la MSF pour détecter ou localiser un incident routier. Une simple différence d'arêtes fait mieux.
- Un certificat éloigné de l'incident n'est pas forcément faux : la MSF désigne un impact topologique (arêtes échangées), pas la cause. Mais ce test ne valide pas non plus cet impact, faute de vérité terrain indépendante.
- Un réseau autoroutier local est presque un arbre. Il convient mal à une méthode qui a besoin de cycles.

## 3. Limites

- 12 jours par an seulement. Les IC sont calculés par incident et ignorent la dépendance entre incidents d'un même jour : ils sont donc sans doute trop étroits.
- Le premier plan (2023, district 4) a été exécuté avant la découverte du défaut. Ses résultats, proches du hasard, sont écartés. L'amendement du protocole a été écrit avant tout calcul de méthode sur 2022/2024.
- Le sous-groupe « visible » est défini par la vitesse : il favorise les témoins fondés sur la vitesse.
- L'heure des incidents est déclarée. Les vitesses PeMS peuvent être imputées par la source ; je ne l'ai pas vérifié.
- Un réglage technique a été corrigé après un arrêt du programme : le paramètre d'une variante de DeltaCon non rapportée.
- CAD et DeltaCon sont des réimplémentations.
- Je n'ai pas pu lire la page des problèmes signalés du dépôt GitHub (limite de requêtes) : le défaut de 2023 y est peut-être déjà connu.

## 4. Relancer

Depuis un dossier de travail contenant `data/`, `compact/` et `code/`, avec `TWO_STAGE` pointant vers `test_lambda2_msf/code` :

    python zipget.py data node_order.npy sensor_meta_feature.csv incidents_y2022.csv incidents_y2024.csv
    bash code/getall.sh
    python code/diag2224.py data compact out
    python code/real_test_2224.py data compact out
    python code/paired.py out

Les données brutes ne sont pas copiées ici (licence non commerciale, volume). `PROTOCOLE.md` contient le plan initial et son amendement.
