# 08 – Objet `Hierarchy` : accès à tous les niveaux et export tabulaire

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** |
| **Type / zone** | `feature` · `cpp-core`, `python` |
| **Milestone** | v1.1 – Python installable |
| **Dépend de** | 07 |
| **Bloque** | 09, 14, 15 |
| **Issue GitHub** | [#23](https://github.com/nicolasdugue/DirectedLouvain/issues/23) — (lien avec #10, #13) |
| **Branche** | `feat/08-hierarchy` |

## Problème
La hiérarchie, qui est un atout de la méthode, est difficile à exploiter :
- en CLI, il faut passer par un fichier `.tree` puis par le binaire `hierarchy` ;
- en Python, `print_level` écrit sur stdout et l'utilisateur doit rediriger puis reparser (voir `logcom`/`logcomlevel2` et `utils.get_partition` dans le notebook) ;
- les indices de niveau ont été source de bugs (PR #10 sur le décalage d'un niveau, issue #13 sur le segfault).

Dans la littérature, on prend surtout le niveau final, mais des usages comparent plusieurs niveaux (agrégations géographiques, modules de gènes).

## Proposition
```python
res = dl.Louvain(seed=1).fit(A)
h = res.hierarchy
len(h)                       # nombre de niveaux
h[0], h[-1]                  # partitions (dict label -> id) ; indices négatifs supportés
h.modularity                 # [Q_d par niveau]
h.sizes(level=-1)            # tailles des communautés
h.to_pandas()                # DataFrame index=label, colonnes level_0..level_k
h.membership(level)          # ndarray aligné sur l'ordre des nœuds d'entrée
h.parent(level, community)   # communauté du niveau supérieur
h.to_json(path) / Hierarchy.from_json(path)
```

## Mise en œuvre prévue
1. **C++** : `Community` stocke déjà les niveaux (`get_level`). On ajoute une méthode `levels_as_arrays()` qui renvoie un `vector<vector<uint32_t>>` (nœud d'origine → communauté), avec des communautés **renumérotées de 0 à k-1 à chaque niveau** (même logique que `display_partition`), et le Q_d de chaque niveau.
2. **Python** : classe `Hierarchy` en pur Python (`hierarchy.py`), immuable, construite à partir de ces tableaux et de la table de labels (issue 06).
3. Convention d'indice **documentée sans ambiguïté** : `h[0]` est la première agrégation, `h[-1]` le niveau final. On vérifie la cohérence avec le format `.tree` existant pour clore définitivement le sujet de la PR #10.
4. `to_pandas()` n'est disponible qu'avec l'extra `pandas` ; un import paresseux donne un message clair si pandas est absent.
5. Fonction `dl.read_tree(path)` pour relire les fichiers `.tree` produits par d'anciennes exécutions. C'est la passerelle pour les résultats déjà publiés.

## Tests de non-régression
- Pour chaque golden : `h[k]` = partition du golden au niveau k, et `h.modularity[k]` = Q_d golden.
- `read_tree(golden.tree)` = `fit()` avec les mêmes options.
- Propriétés : chaque niveau est une agrégation du précédent (partitions emboîtées), Q_d est non décroissant, `parent()` est cohérent.
- Indices négatifs et hors bornes (`IndexError`).

## Critères d'acceptation
- [ ] Tous les niveaux accessibles sans passer par stdout.
- [ ] Export pandas et JSON, et relecture des `.tree` historiques.
- [ ] Convention d'indices documentée avec un exemple.

## Plan de PR
PR unique : C++ (`levels_as_arrays`) → `Hierarchy` → `read_tree` → doc.

## Hors périmètre
Visualisation de la hiérarchie (15). Formats de sortie CLI (09).
