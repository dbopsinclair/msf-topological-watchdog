# Vérifications de la v7 (28/12/2026)
Contrôles faits après coup, sans protocole. Chaque programme est accompagné de sa sortie (`.txt`).
- `corollary2.py` : proposition 1, corollaire 2 et petit exemple, en arithmétique exacte sur 1 458 petits graphes ; nombre de lignes, d'arêtes et de ponts des trois réseaux électriques.
- `ties.py` : la forêt de SciPy est la forêt canonique (coût, puis identifiant) sur 1 400 pas simulés des réseaux électriques.
- `far_turnover.py` : valeurs distinctes et taux de fausses alarmes réalisés du renouvellement.
- `composite.py` : échelle des deux termes du score MSF.

Les deux premiers se lancent tels quels. Les deux autres demandent `confirm.npz`, que `scripts/rebuild_tables.py` écrit dans `work/`.
