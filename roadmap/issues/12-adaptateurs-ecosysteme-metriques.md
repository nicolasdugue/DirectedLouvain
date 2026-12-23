# 12 – Adaptateurs NetworkX / igraph / networkit / graph-tool et module `metrics`

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** |
| **Type / zone** | `feature` · `ecosystem`, `python` |
| **Milestone** | v1.1 – Python installable |
| **Dépend de** | 06, 07, 08 |
| **Bloque** | 13, 14 |
| **Issue GitHub** | [#27](https://github.com/nicolasdugue/DirectedLouvain/issues/27) |
| **Branche** | `feat/12-adapters` |

## Problème
Les utilisateurs manipulent leurs graphes dans NetworkX (le plus fréquent dans les articles relevés : gènes, Telegram, finance), igraph (R et Python, réseaux hospitaliers), networkit (votre notebook) ou graph-tool. Aujourd'hui, chacun réécrit la conversion (voir `utils.load_graph`, `run_directed_louvain` dans le notebook) et la conversion inverse pour annoter les nœuds. Les articles de méthode recalculent aussi NMI et ARI avec scikit-learn.

## Proposition
```python
dl.communities(G_nx)                          # détection automatique du type
dl.from_networkx(G, weight="weight") -> CoreGraph ; dl.from_igraph(g, weight="weight") ; dl.from_networkit(g)
res.to_networkx(G, attr="community")          # écrit G.nodes[n]["community"] (+ level_k)
res.to_igraph_clustering(g)                   # igraph.VertexClustering (utilisable avec plot())
res.to_cdlib()                                # cdlib.NodeClustering -> évaluation cdlib gratuite
dl.metrics.nmi / ari / ami(part_a, part_b)
dl.metrics.directed_conductance(G, part), dl.metrics.flow_matrix(G, part)   # flux inter-communautés
dl.metrics.community_roles(G, part)            # profil source/puits/intermédiaire par communauté
```

## Mise en œuvre prévue
1. `directedlouvain/adapters/` : un fichier par bibliothèque, imports **paresseux**. Les bibliothèques sont des dépendances optionnelles (extras `[networkx]`, `[igraph]`…) ; message d'erreur explicite si elles sont absentes.
2. Conversion **efficace** :
   - NetworkX : `nx.to_scipy_sparse_array(G, weight=...)` (plus rapide que d'itérer sur les arêtes) ;
   - igraph : `g.get_edgelist()` en NumPy, plus l'attribut de poids ;
   - networkit : `g.iterEdgesWeights` ou l'export CSR ;
   - graph-tool : `gt.adjacency`.

   Les **labels** des nœuds (noms NetworkX, attribut `name` d'igraph) sont conservés grâce au mécanisme de l'issue 06.
3. **Graphe non orienté en entrée** : avertissement, puis symétrisation explicite (chaque arête donne deux arcs), en cohérence avec les conventions de l'issue 01.
4. `metrics` : NMI/ARI/AMI implémentées en NumPy (pas de dépendance à scikit-learn) et validées contre scikit-learn en test. Les métriques dirigées s'appuient sur les tableaux `total_incoming_arcs`/`total_outcoming_arcs` déjà calculés en C++ (exposés via `Hierarchy`).
5. Doc : une page « Utiliser avec NetworkX / igraph / … » avec un aller-retour complet.

## Tests de non-régression
- Pour chaque adaptateur et chaque graphe du corpus : partition = golden (mode `--seed`) ; aller-retour `to_networkx` conservant 100 % des nœuds et labels.
- Q_d calculée par la lib = `nx.community.modularity` (dirigé, γ = 1) pour les partitions trouvées.
- NMI/ARI = `sklearn.metrics` à 1e-12.
- CI : un job « dépendances minimales » (sans aucun extra) vérifie que `import directedlouvain` fonctionne.

## Critères d'acceptation
- [ ] NetworkX et igraph pris en charge en entrée comme en sortie (obligatoire) ; networkit et graph-tool en entrée (souhaitable, graph-tool testé seulement sous Linux/conda).
- [ ] Conversion cdlib.
- [ ] Module `metrics` documenté.

## Plan de PR
Sous-issues :
- (12a) NetworkX et métriques ;
- (12b) igraph ;
- (12c) networkit, graph-tool et cdlib.

## Hors périmètre
Backend officiel NetworkX et contribution cdlib (13).
