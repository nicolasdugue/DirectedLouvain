# 04 – Paquet PyPI `directedlouvain` avec wheels précompilées

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** |
| **Type / zone** | `build` · `python` |
| **Milestone** | v1.1 – Python installable |
| **Dépend de** | 03 |
| **Bloque** | 05, 13, et toute diffusion de l'API Python |
| **Issue GitHub** | [#19](https://github.com/nicolasdugue/DirectedLouvain/issues/19) — (répond à #3, #12, #13) |
| **Branche** | `build/04-pypi` |

## Problème
Aucun paquet n'existe sur PyPI : les noms `directedlouvain` et `directed-louvain` sont libres. Les utilisateurs qui veulent du Louvain dirigé en Python se tournent vers NetworkX ou scikit-network (où `modularity='dugue'` est le défaut), qui implémentent votre méthode mais sans votre code. Les issues GitHub #3, #12 et #13 portent toutes sur la difficulté d'utiliser le module Python.

## Proposition
`pip install directedlouvain` fonctionne sans compilateur sur Linux (x86_64, aarch64), macOS (x86_64, arm64) et Windows (x86_64), pour CPython 3.9 à 3.13.

## Mise en œuvre prévue
1. **Structure** :
   ```
   pyproject.toml              # build-backend = scikit_build_core.build
   python/directedlouvain/
       __init__.py             # API publique (issue 07), version
       _core.*.so              # module pybind11 (renommé _core)
       py.typed
   ```
   Le module C++ devient `directedlouvain._core`. Le paquet Python pur l'enveloppe, ce qui permet d'ajouter les issues 06 à 08, 12 et 14 en Python sans recompiler.
2. **`pyproject.toml`** :
   - dépendances : `numpy` obligatoire ; `scipy`, `networkx`, `igraph`, `matplotlib`, `pandas` dans des *extras* (`[networkx]`, `[igraph]`, `[viz]`, `[all]`) ;
   - version unique tirée d'un tag git (`setuptools-scm` ou réglage `scikit-build-core`).
3. **cibuildwheel** dans `.github/workflows/wheels.yml` :
   - déclenché sur un tag `v*` ;
   - construit les wheels et le sdist, et lance `pytest` sur chaque wheel (`CIBW_TEST_COMMAND`) ;
   - publie via *Trusted Publishing* PyPI, sans token stocké ;
   - on passe d'abord par **TestPyPI**.
4. **Compatibilité** : le binding actuel `Community(filename, ...)` reste disponible sous `directedlouvain.Community`, comme alias de `_core.Community`.
5. **Doc** : installation en une ligne dans le README, et badge PyPI.
6. **Nom et licence** : vérifier la licence (`LICENSE`) et réserver le nom tôt (un premier dépôt TestPyPI suffit).

## Tests de non-régression
- `pytest` (goldens, propriétés) lancé **depuis la wheel installée**, pas depuis l'arbre source, sur chaque cible cibuildwheel.
- Smoke test : `python -c "import directedlouvain as dl; dl.Community('karate.txt').run()"` dans un environnement vierge.
- Contrôle de la taille de la wheel (moins de 2 Mo attendu).

## Critères d'acceptation
- [ ] `pip install directedlouvain` sur les 3 OS sans compilateur.
- [ ] Wheels testées automatiquement avant publication.
- [ ] Publication sur TestPyPI, puis PyPI, via tag.
- [ ] Ancienne procédure (CMake manuel) retirée du README.

## Plan de PR
- (a) `pyproject.toml`, paquet Python et renommage en `_core` ;
- (b) workflow cibuildwheel et TestPyPI ;
- (c) publication PyPI réelle, après validation manuelle de (b).

## Hors périmètre
conda-forge (05). Nouvelle API (06, 07).
