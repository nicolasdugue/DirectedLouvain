# 14 – Visualisation des partitions : graphe quotient dirigé, matrice réordonnée, graphe coloré

| Champ | Valeur |
|---|---|
| **Priorité** | **P2 – moyenne** |
| **Type / zone** | `feature` · `viz` |
| **Milestone** | v1.2 – Usage avancé et doc |
| **Dépend de** | 08, 12 (métriques de flux) |
| **Bloque** | 15 |
| **Issue GitHub** | [#29](https://github.com/nicolasdugue/DirectedLouvain/issues/29) |
| **Branche** | `feat/14-plot` |

## Problème
Dans les usages relevés (commerce mondial, transferts hospitaliers, mobilité, Telegram), l'étape qui suit la détection est presque toujours une figure, produite à la main (Gephi, igraph, cartes). La figure **la plus spécifique au dirigé**, les flux orientés entre communautés, n'est fournie par aucun outil standard.

## Proposition
Module `directedlouvain.plot` (extra `[viz]`, matplotlib obligatoire, sans dépendance de layout lourde) :
```python
dl.plot.quotient(G, part, min_flow=0.01, ax=None, layout="spring"|"circular"|coords)
#  nœuds = communautés (taille ∝ effectif), arcs = flux inter-communautés, épaisseur ∝ poids,
#  couleur des nœuds = rôle (source / puits / intermédiaire, d'après metrics.community_roles)
dl.plot.adjacency(A, part, level=-1, ax=None)     # matrice réordonnée par communauté, blocs encadrés,
                                                  # spy plot par blocs pour les gros graphes
dl.plot.graph(G, part, layout=None, ax=None)      # graphe coloré (petits graphes < ~5k nœuds)
dl.plot.sizes(part, log=True)                     # distribution des tailles
```

## Mise en œuvre prévue
1. Calcul du graphe quotient en NumPy/SciPy : `Pᵀ A P`, où P est la matrice d'appartenance creuse. Réutilisé par `metrics.flow_matrix` (12).
2. Layouts : on utilise NetworkX s'il est présent ; sinon, un layout circulaire ou spectral en NumPy. Les coordonnées fournies par l'utilisateur sont acceptées (cartes, coordonnées géographiques pour la mobilité ou le commerce).
3. Palette catégorielle accessible (daltonisme), cohérente entre les fonctions : une communauté garde la même couleur partout. Communautés filtrées regroupées en gris « autres ».
4. Toutes les fonctions renvoient l'`Axes` matplotlib et acceptent `ax=`, pour s'intégrer dans les figures d'articles.
5. Galerie dans la doc (11).

## Tests de non-régression
- **Données, pas pixels** : les fonctions de calcul (quotient, ordre de réordonnancement, rôles) sont testées numériquement. Par exemple, la somme des flux du quotient = poids total, et la diagonale = poids interne utilisé par Q_d.
- **Tests d'images** avec `pytest-mpl` (tolérance RMS) sur 3 ou 4 figures de référence (karate, eu-core), Linux uniquement pour éviter les différences de rendu de polices.
- Smoke tests avec le backend `Agg` sur les 3 OS.

## Critères d'acceptation
- [ ] 4 fonctions documentées, avec une figure dans la galerie.
- [ ] Graphe quotient lisible sur `polblogs` et `eu-core`.
- [ ] Aucune dépendance de visualisation dans l'installation de base.

## Plan de PR
- (a) calculs (quotient, rôles, ordre) et tests numériques ;
- (b) fonctions de tracé et tests d'images.

## Hors périmètre
Hiérarchie, Sankey, exports Gephi et web (15).
