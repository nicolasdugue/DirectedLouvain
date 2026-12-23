# 03 – Build CMake unifié et portable (Linux / macOS / Windows), sans submodule SSH

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** (prérequis du packaging) |
| **Type / zone** | `build` · `cpp-core`, `cli`, `python` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00 |
| **Bloque** | 04, 05, CI multi-OS de toutes les issues |
| **Issue GitHub** | [#18](https://github.com/nicolasdugue/DirectedLouvain/issues/18) — (lien avec #3, #5, #12, #13) |
| **Branche** | `build/03-cmake` |

## Problème
- Il y a **deux systèmes de build** : `Makefile` pour la CLI et `python-binding/CMakeLists.txt` pour le module.
- Le submodule pybind11 pointe sur `git@github.com:...` : **il faut une clé SSH GitHub** pour cloner. C'est la première cause d'échec pour un utilisateur externe.
- La documentation demande de **copier le `.so` à la main** dans le répertoire de travail.
- Points non portables :
  - `#pragma GCC optimize("O3")` dans `graph.hpp` ;
  - `getopt_long` (`include/utils.hpp`) absent sous MSVC ;
  - flags `-ggdb` sans `-O2` en release.
- Le code de `docs/html/` (Doxygen) est versionné : bruit dans les diffs.

## Proposition
Un `CMakeLists.txt` racine unique qui construit :
- `directedlouvain_core` : bibliothèque statique (`graph.cpp`, `community.cpp`, etc.) ;
- les exécutables `community` et `hierarchy` ;
- le module Python, en option (`-DDL_BUILD_PYTHON=ON`), avec pybind11 obtenu par `find_package` ou `FetchContent` (HTTPS) ;
- les tests (`-DDL_BUILD_TESTS=ON`).

## Mise en œuvre prévue
1. `CMakeLists.txt` racine (CMake ≥ 3.18, pour `FindPython3` `Development.Module`) : `CMAKE_BUILD_TYPE=Release` par défaut, `-O3` via les flags CMake, `target_compile_features(cxx_std_17)` (C++17 : `optional`, `string_view`, filesystem ; à valider avec A. Perez).
2. Supprimer `#pragma GCC optimize`.
3. Remplacer `getopt_long` par un petit parseur maison ou par **CLI11** (header-only, licence BSD), avec les mêmes options et les mêmes noms longs. Les tests CLI de l'issue 00 garantissent la compatibilité.
4. Supprimer le submodule `extern/pybind11` et `.gitmodules`.
5. Conserver le `Makefile` comme fin wrapper (`make` → `cmake --build`) pendant une version, avec un message de dépréciation.
6. `docs/html/` : on le sort du dépôt et on le génère en CI (préparation de l'issue 11).
7. CI : matrice Linux (gcc, clang), macOS (clang), Windows (MSVC).
8. README : section « Compilation » réécrite (3 commandes).

## Tests de non-régression
- Tous les goldens **identiques** sur les 3 OS, en mode `-s` et en `--seed` (après l'issue 02).
- Tests de la CLI : chaque option existante (`-f -n -r -s -p -q -g -l -v -h`) a un test de parsing. Les messages d'erreur sur option invalide sont conservés.
- Test d'installation : `cmake --install` puis exécution de `community -h` depuis le préfixe.

## Critères d'acceptation
- [ ] `git clone` en HTTPS puis `cmake -B build && cmake --build build` suffit sur les 3 OS.
- [ ] Plus de submodule.
- [ ] Le module Python se construit avec `-DDL_BUILD_PYTHON=ON` et s'importe dans les tests.
- [ ] CI verte sur la matrice complète.

## Plan de PR
Deux PR :
- (a) CMake racine et suppression du submodule, sans toucher au code ;
- (b) portabilité du code (`getopt`, pragma) et CI Windows/macOS.

## Hors périmètre
Wheels PyPI (04).
