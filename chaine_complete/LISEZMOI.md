# Chaîne complète et sélectivité (28/12/2026)

**Résultat : évaluée de l'alarme à la réparation, aucune des deux chaînes MSF ne dépasse toutes les chaînes sans forêt. À amplitude égale, la MSF ne distingue une panne critique d'une panne redondante que sur un réseau électrique, dans 1 condition sur 42 selon la règle complète.**

Protocole et code déposés sur GitHub avant les calculs principaux (commit `3131db0`, 28/12/2026, 10 h 53 UTC). Sources : dossier `tables/`.

## A. Chaîne complète (840 flux nouveaux, seuils fixés sur des flux séparés)

### Constaté, événements brusques, cible de 0,1 fausse alarme pour 100 pas
Un événement manqué compte pour 0. « Instant vrai » : mesure de la v6. Source : `chain_known_time_vs_alarm.csv`.

| Chaîne | Cause (F1, 720 flux) : instant vrai → alarme | Réparation (k = 20, 480 flux) : instant vrai → alarme |
|---|---|---|
| MSF d'origine (score, certificat) | 0,246 → **0,174** | 0,293 → 0,275 |
| MSF renforcée (d_W ou nombre d'arêtes, arêtes sortantes) | 0,302 → 0,301 | 0,293 → 0,291 |
| CAD | 0,917 → 0,917 | 0,257 → 0,257 |
| Arête par arête | 1,000 → 1,000 | 0,138 → 0,138 |
| Somme absolue, puis tri direct (moins chères d'abord) | 1,000 → 1,000 | 0,354 → 0,354 |
| Somme absolue, puis intermédiarité (hors règle) | – | 0,469 → 0,469 |

- **Règle 1, non satisfaite** (`chain_tests.csv`). Cause : les deux chaînes MSF sont sous les trois autres, de 0,62 à 0,83. Réparation : elles dépassent la chaîne arête par arête (+0,136 et +0,153), dépassent CAD de moins de 0,05 (+0,018, IC [−0,004 ; 0,037], et +0,034, [0,018 ; 0,049]) et restent sous le tri par coût (−0,079 et −0,063).
- **Règle 2 : l'instant connu n'est trompeur que pour la cause de la chaîne MSF d'origine** (−0,073, IC [−0,081 ; −0,064]). La perte vient des événements manqués (0,072), pas du retard (0,001) : pannes de nœud, F1 0,200 → 0 ; pannes de relais, 0,206 → 0,012 (`chain_end_to_end.csv.gz`).
- **Détection** (`chain_detection.csv`, 840 événements) : somme absolue et coût total 1,000 ; CAD 0,957 ; d_W 0,787 ; score MSF 0,570 ; d_H 0,556. Taux de fausses alarmes réalisés : 0,102 ; 0,111 ; 0,094 ; 0,097 ; 0,085 ; 0,042.
- **Fausses alarmes antérieures** : 0,25 par flux pour la somme absolue, 0,23 pour CAD et d_W, 0,20 pour le score MSF. Si la surveillance s'arrête à la première, la détection tombe à 0,792 (somme absolue), 0,838 (CAD), 0,636 (d_W) et 0,499 (score MSF).
- **Réparations gaspillées sur fausse alarme** (`chain_interventions.csv`, par flux) : MSF d'origine 3,0 ; MSF renforcée 1,3 ; CAD 3,2 ; arête par arête 5,8 ; somme absolue avec tri par coût 0,004. Dans ce dernier cas, aucune arête ne dépasse en général le seuil de localisation, donc rien n'est réparé.

### Constaté, régime progressif (120 flux) : toutes les chaînes échouent presque
Source : `chain_sensitivity.csv`, cible 0,1.
- La somme absolue détecte tout, à 0,967 dès le premier pas, mais **trop tôt pour localiser** : F1 de 0,000 et rien de réparé. CAD : F1 0,193, réparation 0,035. MSF renforcée : 0,022 et 0,020. **Ici, la chaîne MSF renforcée fait mieux que la somme absolue, à un niveau très faible.**
- Comparer avec le graphe de 11 pas plus tôt aide peu : CAD 0,195, MSF renforcée 0,034, arête par arête 0,287 (au lieu de 0,005).

### Réanalyse ajoutée après coup : événements faibles
Les événements ci-dessus sont forts, donc presque tous détectés au pas même. `weak_events.py` combine alarme et localisation dans les 108 conditions de `robustesse/` (données déjà connues, seuil de 0,5 pour 100 pas, lecture au seul pas de l'événement). **Cette analyse n'était pas au protocole.** Source : `chain_weak_events.csv`.
- L'instant connu surestime la chaîne MSF d'origine d'au moins 0,05 dans 38 conditions sur 108 pour la cause et 43 sur 108 pour la réparation ; jamais pour CAD ni pour le contrôle arête par arête. Exemple : 0,5 % des arêtes retirées au hasard, dérive moyenne, réparation 0,188 → 0,000 (CAD 0,236).
- Favorable à la MSF : contre CAD, sa chaîne est meilleure dans 6 conditions pour la cause (réseaux électriques, 8 % des lignes retirées) et 19 pour la réparation, dont 9 d'au moins 0,05. Elle ne dépasse les deux autres chaînes à la fois dans aucune condition.

## B. Sélectivité (42 conditions, 5 760 paires de pannes)

Dans chaque paire, les deux pannes ont le même coût à 0,1 % près sur les quatre familles et à 4 % près sur les réseaux électriques (écart médian). La panne critique fait perdre plus d'efficacité dans au moins 96 % des paires de chaque condition (`selectivity_pairs.csv`). J = détection des critiques moins détection des redondantes.

### Constaté
- **Favorable : 1 condition sur 42**, pour le score et pour d_H. Réseau à 300 nœuds, 5 lignes retirées, dérive faible : score 0,95 contre 0,23, d_H 0,87 contre 0,17 (`selectivity_rule.csv`). Avec la dérive moyenne, J tombe de 0,72 à 0,22 pour le score.
- Sélectif sans dépasser tous les autres : d_H dans 3 autres conditions, le score dans 2, toutes sur les réseaux électriques. d_W : aucune.
- **Sens inverse sur les quatre familles simulées** : d_W détecte significativement plus les pannes *redondantes* dans 8 conditions sur 18, le score dans 2. Exemple : 20 arêtes retirées, dérive faible, d_W 0,47 contre 0,62 (`selectivity_detection.csv`).
- À coût égal, les arêtes critiques ne sont pas plus souvent dans la forêt sur ces familles (0,18 à 0,20 contre 0,21 à 0,23). Elles le sont sur les réseaux : 0,68 à 0,72 contre 0,53 à 0,60 (118 nœuds), 0,78 à 0,87 contre 0,30 à 0,41 (300 nœuds).
- **D'autres signaux sont plus sélectifs.** J ≥ 0,05 (sans test) dans 32 conditions pour λ2 et 20 pour DeltaCon à ε fixe, contre 7 pour le score et d_W, 5 pour d_H et CAD. Sans seuil, DeltaCon à ε fixe est plus fort pour la panne critique dans 76 à 100 % des paires des quatre familles, le score dans 34 à 51 %.
- La somme absolue et le contrôle arête par arête ne distinguent presque rien (|J| ≤ 0,05), comme attendu par construction.

### Déduit
- Être dans la forêt et être critique sont deux choses différentes : à coût égal, la forêt ne renseigne sur l'importance que dans les réseaux peu maillés.
- J dépend du seuil : un détecteur qui voit toutes les pannes a J = 0 même si son signal est plus fort pour les critiques. L'avantage de la MSF dans la condition favorable vient en partie de là. Sans seuil, le score y est plus fort pour la critique dans 95 % des paires, CAD dans 90 %, l'efficacité globale dans 100 %.
- λ2, peu performant au tableau 2 de la v6, répond mieux aux pannes critiques. Le classement des détecteurs dépend donc de ce qu'on veut détecter.

## Limites
- Pannes simulées ; réparations immédiates et de même coût ; une seule panne par flux.
- Intervalles calculés à seuils fixes : ils ne contiennent pas l'incertitude des seuils.
- « Critique » est défini par les plus courts chemins, comme l'efficacité. Une autre définition pourrait changer le résultat.
- Les 60 répétitions de chaque réseau électrique partagent une seule topologie. La condition favorable repose sur un seul réseau et demande une confirmation.
- DeltaCon suit la formule imprimée. Le fil de validation a montré que le code des auteurs utilise un autre coefficient (`validation_cad_deltacon/`). DeltaCon n'entre pas dans les règles de la partie A. Dans la partie B, ajouter cette variante ne pourrait que rendre la règle plus difficile à satisfaire. Les chiffres de DeltaCon donnés ici ne valent que pour la formule imprimée.

## Refaire
Copier dans un même dossier les programmes de `test_lambda2_msf/code/`, `robustesse/code/` et `code/`, puis (environ 1 h 15 sur 4 cœurs) :
```
python chain.py thr sortie --v5 raw/calibration_v5.npz
python chain.py cal sortie
python chain.py run sortie --loc test_lambda2_msf/tables/thresholds.json
python selectivity.py sortie
python analyze_chain.py sortie tables
python analyze_selectivity.py sortie tables
python weak_events.py <raw/robustness.tar.gz décompressé> tables/chain_weak_events.csv
```
Les sorties brutes sont dans `raw/chaine_complete/` (dépôt GitHub).
