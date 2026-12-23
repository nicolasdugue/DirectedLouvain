# 07 – API Python idiomatique : `communities()`, `Louvain().fit()`, `modularity(G, partition)`

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** |
| **Type / zone** | `feature` · `python` |
| **Milestone** | v1.1 – Python installable |
| **Dépend de** | 01, 02, 06 |
| **Bloque** | 08, 10, 12, 14 |
| **Issue GitHub** | [#22](https://github.com/nicolasdugue/DirectedLouvain/issues/22) |
| **Branche** | `feat/07-python-api` |

## Problème
L'API actuelle (`Community(filename, precision, gamma, reproducibility, renumbering, random)`, puis `run()` et `print_level()`) a plusieurs défauts :
- elle impose un fichier ;
- elle affiche sur stdout au lieu de renvoyer des données ;
- l'argument `random` est obligatoire et sans valeur par défaut (piège dans `pybind_main.cpp`) ;
- elle expose des détails internes (`renumbering`, `reproducibility`).

Les articles de méthode ont besoin de **Q_d pour une partition arbitraire** (DSCAN, MMDCD, DIGRAC…), ce que la lib ne fournit pas.

## Proposition
Trois points d'entrée, alignés sur les conventions de NetworkX et de scikit-network/sklearn :

```python
import directedlouvain as dl

# 1. Fonctionnel, le plus simple
part = dl.communities(G, weight="weight", resolution=1.0, seed=42, level=-1)
# -> dict {label: community_id}

# 2. Style estimateur (sklearn / sknetwork)
model = dl.Louvain(resolution=1.0, seed=42, tol=1e-4, random=True)
res = model.fit(A)                # A : scipy.sparse, ndarray, DataFrame, fichier...
res.labels_                       # ndarray, niveau final
res.hierarchy                     # objet Hierarchy (issue 08)

# 3. Mesure
dl.modularity(G, partition, resolution=1.0, weight="weight")   # Q_d^γ (issue 01)
```

## Mise en œuvre prévue
1. `directedlouvain/api.py` : `communities`, `Louvain`, `modularity`, avec des docstrings NumPy complètes et exemples (`doctest`).
2. `modularity` est implémentée **en C++** : on construit une `Community` avec une partition initiale fournie (le mécanisme `init_partition` existe déjà pour `-p`) puis on appelle `modularity(γ)`. Un fallback NumPy sert d'oracle de test.
3. Noms d'arguments harmonisés avec NetworkX : `resolution` (plutôt que `gamma`, en gardant un alias), `threshold`/`tol` (plutôt que `precision`), `seed`.
4. Les sorties du C++ (logs) sont envoyées vers le module `logging` Python, plus de `print` ; `verbose=True` règle le niveau.
5. Typage : stubs `.pyi` pour `_core` et annotations dans `api.py`, vérifiés par `mypy --strict` en CI.
6. L'ancienne classe `Community` reste disponible, avec un `DeprecationWarning` qui pointe vers la nouvelle API.

## Tests de non-régression
- `dl.communities(file, seed=s)` = partition golden du binaire CLI avec `--seed s`, sur tout le corpus.
- `dl.modularity(G, golden_partition)` = Q_d golden, et = oracle, et = `networkx.community.modularity` (pour γ = 1).
- `doctest` des docstrings.
- Tests d'erreurs : partition incomplète, labels inconnus, γ ≤ 0.

## Critères d'acceptation
- [ ] Les trois points d'entrée sont documentés et testés.
- [ ] `modularity()` est disponible pour toute partition, avec n'importe quel type d'entrée.
- [ ] Aucun `print` sur stdout depuis la lib.
- [ ] L'ancienne API fonctionne et émet un avertissement.

## Plan de PR
- (a) `modularity()` C++ et Python ;
- (b) `communities` et `Louvain.fit` ;
- (c) dépréciation de l'ancienne API et migration du notebook `HelloWorld`.

## Hors périmètre
Objet résultat hiérarchique riche (08). Multi-runs (10).
