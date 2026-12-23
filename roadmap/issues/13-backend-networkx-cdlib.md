# 13 – Backend NetworkX (dispatch) et intégration dans cdlib

| Champ | Valeur |
|---|---|
| **Priorité** | **P3 – basse** (fort impact, mais dépend de projets externes) |
| **Type / zone** | `feature` · `ecosystem` |
| **Milestone** | v1.3 – Écosystème et visualisation |
| **Dépend de** | 04, 12 |
| **Issue GitHub** | [#28](https://github.com/nicolasdugue/DirectedLouvain/issues/28) —, et issues ou PR côté NetworkX et cdlib |
| **Branche** | `feat/13-nx-backend` |

## Problème
`nx.community.louvain_communities` gère déjà le dirigé en citant votre rapport de 2015, mais en pur Python, donc lent sur de gros graphes. Beaucoup d'articles (gènes, Telegram, finance) l'utilisent : la méthode est reconnue, mais votre implémentation n'est pas utilisée. cdlib, la référence pour comparer des algorithmes de détection de communautés, n'a pas de Louvain dirigé natif.

## Proposition
1. **Backend NetworkX** (mécanisme `backend=` / entry points `networkx.backends`, NetworkX ≥ 3.2) :
   ```python
   nx.community.louvain_communities(G, resolution=1, seed=0, backend="directedlouvain")
   ```
   Ou automatiquement via `NETWORKX_AUTOMATIC_BACKENDS`. Les utilisateurs NetworkX bénéficient du C++ **sans changer leur code**.
2. **cdlib** : PR upstream ajoutant `algorithms.directed_louvain(g, resolution, randomize)` qui appelle `directedlouvain` si le paquet est installé.

## Mise en œuvre prévue
1. Entry point `networkx.backends = directedlouvain = directedlouvain.nx_backend:BackendInterface` et `networkx.backend_info`.
2. Implémenter `louvain_communities` et `louvain_partitions` (générateur par niveau, rendu possible par l'issue 08) avec **la même signature** que NetworkX : `weight`, `resolution`, `threshold`, `max_level`, `seed`. Correspondance `threshold` → `precision`.
3. Documenter les **différences de résultats** attendues avec l'implémentation NetworkX (ordre de visite, générateur aléatoire), puisque NetworkX tolère des résultats différents entre backends.
4. Faire passer la suite de tests NetworkX du backend (`networkx/algorithms/community/tests/test_louvain.py`), en marquant explicitement les tests non applicables.
5. cdlib : prendre contact avec les mainteneurs, PR avec tests, puis mention dans la doc cdlib.

## Tests de non-régression
- Tests NetworkX des backends exécutés dans notre CI.
- Q_d obtenue via le backend comparable statistiquement à celle de l'implémentation NetworkX (50 seeds sur LFR, Q moyen supérieur ou égal à moins 1 %), et partition = golden pour un seed donné.
- Benchmark publié : rapport de vitesse face à NetworkX pur sur LFR 10k, 100k et 1M.

## Critères d'acceptation
- [ ] `backend="directedlouvain"` fonctionne et est documenté.
- [ ] PR cdlib ouverte (merge hors de notre contrôle).
- [ ] Page de benchmark.

## Plan de PR
- (a) backend NetworkX dans ce dépôt ;
- (b) PR externe cdlib, suivie dans l'issue.
