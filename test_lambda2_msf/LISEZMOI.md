# Test « λ2 ou EdgeCount » + localisation MSF, contre CAD et DeltaCon (22/12/2026)

Copie du code soumis ; les fichiers soumis n'ont pas été modifiés.

Relancer (environ 45 min sur 4 cœurs), depuis `code/` :

    python two_stage.py --config cfg.json --out res --stage cal
    python two_stage.py --config cfg.json --out res --stage bench
    python analyze.py res <raw_results.csv soumis> tables
    python analyze_operating_point.py res tables
    python timing.py tables/runtime_ms.csv

- `tables/check_vs_submitted.csv` : accord avec la campagne soumise.
- `mode` : `far` = 0,5 dépassement pour 100 pas (réglage de l'article) ; `arl0` = ARL0 censuré visé 300 ; `operating_point_max*` = seuil égal au maximum des 20 flux de calibration de chaque topologie.
- Les flux avec événement sont arrêtés à t*+10 (t*+19 pour la vérité d'impact progressive).
- CAD et DeltaCon sont mes réimplémentations exactes (inverses denses), pas le code des auteurs.
- DeltaCon-Attr ne traite que les arêtes ajoutées ou supprimées et ne fixe pas de seuil. Extension ajoutée ici : une arête est candidate si |Δcoût| dépasse le seuil calibré de EdgeDiff. L'ensemble obtenu coïncide presque toujours avec EdgeDiff. `*_oracleK` garde les K premières arêtes, K étant la vraie taille : favorable, non réalisable en pratique.
