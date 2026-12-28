# Validation de CAD et de DeltaCon (28/12/2026)

La v6 dit que CAD et DeltaCon sont des réimplémentations jamais confrontées aux résultats publiés (sections 6.2 et 6.11). Ce dossier fait cette confrontation. Aucun ancien tableau n'est modifié. Il n'y a pas eu de protocole écrit avant ces calculs : ils sont à présenter comme un contrôle fait après coup.

## Conclusions
1. **CAD est validé**, avec deux réserves : l'article d'origine ne publie pas assez de données pour refaire ses valeurs numériques, et son code d'origine n'a pas été trouvé.
2. **DeltaCon suit la formule imprimée, mais pas le code des auteurs.** Seul le coefficient de leur code redonne leurs tableaux. Avec lui, DeltaCon détecte 0,974 des événements au lieu de 0,874 (840 flux, 0,1 fausse alarme pour 100 pas).
3. **La forêt n'en sort pas renforcée** : la v6 sous-estimait un concurrent sur les graphes simulés. Le score MSF reste à 0,595 et `d_W` à 0,794.
4. **MSF canonique** : aucune différence avec l'ordre (coût, identifiant) annoncé dans l'article.

## Sources
- CAD : Sricharan et Das, SIGMOD 2014, <https://userpages.cs.umbc.edu/kdas1/papers/SIGMOD14_cad.pdf>.
- DeltaCon : Koutra et al., SDM 2013, <https://web.eecs.umich.edu/~dkoutra/papers/DeltaCon_KoutraVF_withAppendix.pdf> ; TKDD 2016, <https://web.eecs.umich.edu/~dkoutra/papers/DeltaCon_TKDD16.pdf>.
- Code Matlab de D. Koutra : <http://web.eecs.umich.edu/~dkoutra/CODE/deltacon.zip>. Sa licence interdit la redistribution : il n'est pas copié ici.
- Code de CADDeLaG, une version distribuée de CAD : <https://github.com/olemengshoel/caddelag>.
- `netrd` 0.3.0, réimplémentation indépendante de DeltaCon et des résistances.

## CAD
**Constaté**
- La formule est la même : ΔE = |ΔA| × |Δc|, avec c = V_G (l⁺_ii + l⁺_jj − 2 l⁺_ij). Écart maximal de 6·10⁻¹⁴ avec le même calcul fait sur les résistances de `netrd` ; écart relatif de 3·10⁻¹⁵ avec les temps d'aller-retour exacts ; accord avec des marches aléatoires simulées (`independent_checks.py`).
- L'article DeltaCon de 2016 (tableau VII) publie les classements donnés par CAD sur de petits graphes. Sur 13 comparaisons, 11 ordres d'arêtes sont identiques. Une 12e est compatible (K100-m10K100, liste publiée tronquée). La 13e (w20B200-m3B200) diffère : la publication met l'arête 101-150 avant 2-4, nous les trouvons à égalité ; l'ordre publié est lu dans la teinte des nœuds de leur figure 5 (`tables/attribution_table7.csv`).
- Exemple de l'article CAD (figure 1) : l'ordre des cinq arêtes du tableau 1 est retrouvé, et les trois arêtes anormales sont en tête. **Les valeurs ne le sont pas** (`cad_toy.py`).

**Non validable**
- Valeurs du tableau 1 de CAD : les poids ne sont pas donnés. Ils ont été déduits de la largeur des traits de la figure (multiples entiers de 1 à 7), ce qui est une hypothèse.
- AUC de 0,88 (section 4.1) : les paramètres du mélange gaussien et du bruit ne sont pas donnés. De plus, avec la règle écrite, presque tous les nœuds sont anormaux. Un essai au niveau des arêtes, à 700 points, donne une AUC élevée à CAD (0,94 à 1,00), mais aussi à la seule variation de poids (0,96 à 0,98), que l'article donne proche du hasard. **Ce résultat publié n'est donc pas reproduit**, sans que l'on puisse dire pourquoi.

**Graphes déconnectés**
- L'article CAD n'en parle pas. Notre code prend la pseudo-inverse du graphe entier et le volume total. C'est la formule appliquée telle quelle, et non un calcul séparé avec le volume de chaque composante.
- Conséquence : si un pont est retiré, le temps d'aller-retour calculé reste fini et peut même baisser (42 à 12,8 sur deux cliques de 5 nœuds), alors qu'il devrait être infini. Le score de l'arête reste positif.
- Le classement publié pour CAD sur wS100-m3S100 et sur Custom18 n'est retrouvé qu'avec cette convention. Avec un temps infini, seuls 8 ordres d'arêtes sur 13 sont identiques. Déduction : c'est aussi la convention utilisée par les auteurs de DeltaCon.
- Effet sur la v6 : 285 des 840 événements coupent le graphe. Avec un temps infini, aucun événement ne change de statut. F1 sur la cause : 0,923 au lieu de 0,919. Réparation (k = 20) : 0,268 au lieu de 0,260.
- CADDeLaG utilise la résistance sans le volume V_G. Avec cette variante, la détection passe de 0,965 à 0,977 et le F1 de 0,919 à 0,946.

## DeltaCon
**Constaté**
- Notre code donne la même distance que `netrd` (0,58397403317). Tous deux suivent la formule imprimée, ε = 1/(1 + d_max).
- Le code des auteurs (`inverse_LBP.m`) fait autre chose : c1 = 2 + Σd, c2 = Σd² − 1, h = √((−c1 + √(c1² + 4c2)) / (8c2)), a = 4h²/(1 − 4h²), c = 2h/(1 − 4h²), S = [I + aD − cA]⁻¹ par une série de 7 termes, puis un facteur 0,01. L'article de 2016 dit seulement que les paramètres suivent un article de 2011 et assurent la convergence.
- Tableaux 4 à 6 de 2013, 15 valeurs calculées : leur code redonne les 15, à l'arrondi et au choix de l'arête retirée près. La formule imprimée n'en redonne qu'une (`tables/deltacon_published_values.csv`). Exemple, B10 : publié 0,07 ; code des auteurs 0,065 à 0,067 ; formule 0,31 à 0,33. Les trois lignes à 10 arêtes retirées au hasard ont été refaites avec le code Matlab seulement : 0,100, 0,0001 et 0,130 pour 0,10, 0,001 et 0,13 publiés.
- Avec la formule, deux différences deviennent négatives : la propriété P3 annoncée par les auteurs n'est plus respectée.
- DeltaCon-Attr, tableau VII : avec le coefficient des auteurs, 12 ordres de nœuds sur 13 sont identiques ou compatibles, et le 13e (w2P100-w5P100) ne diffère que par des égalités. Avec la formule, 5 sont identiques.

**Effet sur la v6** (mêmes flux et mêmes graines)

| Mesure | v6, ε recalculé | v6, ε fixe | Coefficient des auteurs | CAD |
|---|---|---|---|---|
| Détection, 0,02 fausse alarme / 100 pas | 0,864 | 0,938 | 0,957 | 0,932 |
| Détection, 0,1 | 0,874 | 0,952 | **0,974** [0,963 ; 0,985] | 0,965 |
| Détection, 0,5 | 0,895 | 0,969 | 0,986 | 0,986 |
| dont régime progressif, 0,1 | 0,133 | 0,667 | 0,817 | 0,758 |
| F1 sur la cause, version étendue | 1,000 | 1,000 | 1,000 | 0,919 |
| F1 sur la cause, taille de référence | 0,866 | – | 0,890 | – |
| Réparation, k = 20 | 0,278 | – | 0,267 | 0,260 |

- À 0,1, la différence avec CAD n'est pas significative (9 événements contre 2, p = 0,065). À 0,02, DeltaCon passe devant (25 contre 4, p < 0,001, sans ajustement).
- L'écart de DeltaCon dans la v6 venait surtout du régime progressif.
- Robustesse, graphes simulés à 500 nœuds : de 0,924 / 0,775 / 0,523 (dérive faible, moyenne, forte) à 0,996 / 0,974 / 0,824.
- **Effet inverse sur les réseaux électriques** : de 1,000 à 0,722 sur 118 nœuds et de 1,000 à 0,733 sur 1 354 nœuds, à dérive faible. Panne d'une seule ligne, à dérive faible : de 1,000 à 0,123 sur 118 nœuds et de 0,686 à 0,028 sur 1 354 nœuds (`tables/n1_deltacon.csv`). Sur 300 nœuds, le coefficient est inutilisable : le système ne converge pas (rayon spectral 2,24). La borne est établie pour un graphe sans poids, et ces réseaux ont des poids très inégaux.
- `DeltaCon.m` met tous les poids à 1. Nous gardons les poids, comme l'exige leur tableau 5.

Aucune des deux versions n'est donc « la bonne » partout. Pour l'article, le plus sûr est de donner les deux.

## MSF canonique et égalités de poids
- Les campagnes utilisent `scipy`, pas l'algorithme de Kruskal de l'article. Sur 1 400 graphes et 802 retraits de ligne, les deux forêts sont identiques, comme leur renouvellement (`tables/ties.csv` pour les 1 400 graphes).
- Aucun coût répété sur les graphes simulés. Des coûts répétés existent sur les réseaux électriques à dérive faible. La règle d'égalité y change en moyenne 0,6 arête (118 nœuds) et 3,5 arêtes (300 nœuds) de la forêt : elle est à signaler dans l'article.
- Il s'agit d'un contrôle par échantillon, pas d'une preuve : `scipy` ne garantit pas cet ordre.

## Non mesuré
- Colonne DeltaCon des données routières (tableau 9), des graphes de 2 000 nœuds, de la première campagne et des délais.

## Refaire
Réunir dans un dossier `two_stage.py`, `experiments_watchdog_revised.py`, `cfg.json`, `analyze_defs.py` (`test_lambda2_msf/code/`), `robust.py` (`robustesse/code/`) et `code/`. Extraire `raw/confirmatory_campaign.tar.gz` dans `confirm/`.
```
python variants.py bench var ; python variants.py cal var        # environ 35 min sur 4 cœurs
python repair_variants.py confirm/thresholds.json repair.csv
python analyze_variants.py var confirm repair.csv tables
python attribution_table7.py tables/attribution_table7.csv
python deltacon_formula.py tables/deltacon_published_values.csv
octave --no-gui -q deltacon_published.m <dossier de DeltaCon.m>
python cad_toy.py SIGMOD14_cad.pdf
python independent_checks.py
python ties.py tables/ties.csv
python robust_deltacon.py cal rob --only strength,n250,n1000,grid118,grid1354    # puis event, puis n1
python compare_robust.py tables/robustness_detection_deltacon.csv rob ../robustesse/tables
```
