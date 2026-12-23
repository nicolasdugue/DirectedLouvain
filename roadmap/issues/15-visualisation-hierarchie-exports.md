# 15 – Visualisation de la hiérarchie et des dynamiques, diagnostics, exports Gephi et web

| Champ | Valeur |
|---|---|
| **Priorité** | **P3 – basse** |
| **Type / zone** | `feature` · `viz`, `ecosystem` |
| **Milestone** | v1.3 – Écosystème et visualisation |
| **Dépend de** | 08, 10, 14 |
| **Issue GitHub** | [#30](https://github.com/nicolasdugue/DirectedLouvain/issues/30) |
| **Branche** | `feat/15-hierarchy-viz` |

## Problème
- La structure hiérarchique, qui est le propre de Louvain, n'est presque jamais montrée dans les articles faute d'outil.
- Les études temporelles (commerce 2010–2020, phases de campagne, fenêtres sur X) comparent des partitions successives à la main.
- Beaucoup d'utilisateurs finissent dans Gephi.

## Proposition
```python
dl.plot.hierarchy(h, kind="icicle"|"dendrogram")      # niveaux emboîtés, largeur ∝ effectif
dl.plot.alluvial([part_2010, part_2015, part_2020])    # Sankey entre instantanés ou entre niveaux
dl.plot.diagnostics(h)                                 # Q_d par niveau, nombre de communautés par niveau
dl.plot.resolution_profile(prof)                       # sortie de l'issue 10 : k et Q_d en fonction de γ
dl.export.gexf(G, h, path) ; dl.export.graphml(G, h, path)   # attributs community_level_k
dl.export.json_graph(G, h, path)                       # pour d3 / sigma.js
```

## Mise en œuvre prévue
1. **Alignement des partitions** entre instantanés : appariement des communautés par Jaccard maximal (algorithme hongrois via `scipy.optimize.linear_sum_assignment`), pour garder des couleurs stables dans le temps. Fonction `dl.align(partitions)` exposée et testée séparément.
2. Sankey en matplotlib pur (rubans de Bézier). Option `backend="plotly"` si plotly est installé, pour l'interactivité.
3. Icicle et dendrogramme à partir de `Hierarchy.parent()`.
4. Exports : GEXF et GraphML écrits sans dépendance (XML via la bibliothèque standard) ; attributs `community_level_0..k`, `in_strength`, `out_strength`. Testés en relecture par NetworkX et dans Gephi (vérification manuelle documentée).
5. Exemple « commerce mondial » sur 3 instantanés dans la galerie.

## Tests de non-régression
- `align` : sur des partitions permutées, on retrouve la permutation exacte ; propriétés de symétrie.
- Exports : relecture par `nx.read_gexf` et `nx.read_graphml`, puis égalité des attributs avec la `Hierarchy` d'origine.
- Tests d'images `pytest-mpl` pour icicle, alluvial et diagnostics.

## Critères d'acceptation
- [ ] Hiérarchie, alluvial et diagnostics disponibles.
- [ ] Exports GEXF et GraphML relus sans perte.
- [ ] Exemple temporel dans la galerie.

## Plan de PR
- (15a) `align`, alluvial et hiérarchie ;
- (15b) diagnostics et profil de résolution ;
- (15c) exports.
