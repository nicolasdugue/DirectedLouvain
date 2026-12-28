# 21 – Qualité du code : formateurs, linters et analyse statique

| Champ | Valeur |
|---|---|
| **Priorité** | P2 – moyenne (étape 1 sans risque tout de suite ; étape 2 après la pile de PR) |
| **Type / zone** | `tooling` · `build`, `ci`, `cpp-core`, `python` |
| **Milestone** | v1.1 – Python installable (étapes 1-2) ; étape 3 au fil de l'eau |
| **Dépend de** | 00, 03 (CMake, CI) ; étape 2 : fusion de la pile #14 → #36 → … → #40, #41, #42 |
| **Issue GitHub** | [#47](https://github.com/nicolasdugue/DirectedLouvain/issues/47) |
| **Branche** | `build/21-linters` (étape 1), puis une PR par étape |

## Problème
Le dépôt n'a ni formateur, ni linter, ni analyse statique : seulement `-Wall -Wextra` dans `CMakeLists.txt`. Plusieurs incidents récents auraient été évités par un outil :
- un `ci.yml` invalide (deux-points non quoté dans un `name:`) a **désactivé la CI sans bruit sur trois PR** : `check-yaml` et `actionlint` le refusent ;
- des en-têtes POSIX inutilisés (`<sys/mman.h>`, `<fcntl.h>`) ont **cassé le build MSVC** : `misc-include-cleaner` signale les inclusions inutiles et les en-têtes atteints seulement de façon transitive ;
- une globale nommée `gamma` entrait en conflit avec `::gamma` (glibc) : `-Wshadow` ;
- les identifiants de nœuds sont lus par `atoi` (`src/graph_friend_static.cpp`), sans détection d'erreur et avec un débordement silencieux au-delà de 2³¹ : `cert-err34-c` ;
- les poids sont tronqués en entiers (issue 18) par `get_weighted_{out,in}_neighbor`, qui renvoient `unsigned int` : `bugprone-narrowing-conversions` et `-Wfloat-conversion` le signalent **directement**.

Le style est hétérogène (`if(` et `if (`, `vector < int >`, alignements à la main, ~120 lignes avec espaces en fin de ligne). Un reformatage massif maintenant entrerait en conflit avec toutes les PR ouvertes.

## Proposition
Mettre les outils en place **sans reformater le code existant**, en mode **non bloquant**, puis durcir par étapes :
1. **Maintenant** : configurations et job CI `lint` non bloquant (`continue-on-error: true`).
2. **Après la fusion de la pile de PR** : un commit unique de reformatage par outil, ignoré par `git blame`, puis le job devient bloquant.
3. **Au fil de l'eau** : corrections clang-tidy, check par check, chacun promu en erreur une fois à zéro.
4. **CodeQL** (configuration par défaut de GitHub), activé dans les réglages du dépôt.

## Mise en œuvre prévue
### Étape 1 – configurations et CI non bloquante (cette PR)
- **`.pre-commit-config.yaml`** :
  - `pre-commit-hooks` : `trailing-whitespace`, `end-of-file-fixer`, `check-yaml`, `check-added-large-files` (512 Ko ; le plus gros fichier suivi fait 264 Ko), `check-merge-conflict` ;
  - `ruff-check` et `ruff-format --check` ;
  - `clang-format` **épinglé en v18** (`mirrors-clang-format`), en mode `--dry-run --Werror` ;
  - `actionlint`.

  Exclusions : `docs/html/`, `tests/golden/`, `tests/data/`, `examples/*.txt` (données exactes à l'octet), notebooks, `LICENSE`.
- **`.clang-format`** : `BasedOnStyle: Google`, `IndentWidth: 4`, `ColumnLimit: 0` (aucun re-découpage de ligne), modificateurs d'accès indentés, commentaires de fin de ligne et ordre des `#include` laissés tels quels. Le style a été choisi en mesurant le diff : **~405 lignes changées sur 2 443** (dont ~120 d'espaces en fin de ligne), contre ~800 pour LLVM ou Google bruts.
- **`.clang-tidy`** :
  - checks : `bugprone-*`, `performance-*`, `cert-err34-c`, `misc-include-cleaner`, `modernize-use-nullptr`, `modernize-use-override` ;
  - checks désactivés car bruyants : `bugprone-easily-swappable-parameters`, `bugprone-suspicious-include` (les `*_friend_static.cpp` inclus sont voulus), `performance-avoid-endl` ;
  - `HeaderFilterRegex: '(include/|src/).*'` : `src/` est nécessaire, car les `*_friend_static.cpp` ne sont pas des unités de compilation ;
  - `WarningsAsErrors: ''`.
- **ruff** dans `pyproject.toml` : `line-length = 120`, `target-version = "py39"`, `select = E, F, W, I, B, UP, NPY, PT, SIM`, `force-exclude`. Aucune exception par fichier n'est nécessaire : les `# noqa: E402` existants couvrent les imports après `sys.path.insert`.
- **CMake** :
  - cible d'interface `dl_warnings` appliquée aux seules cibles du projet (pas à Catch2, pybind11 ni aux tests) : `-Wall -Wextra -Wshadow -Wpedantic`, et `/W4` sous MSVC ;
  - `DL_STRICT_WARNINGS` (OFF) ajoute `-Wconversion -Wsign-conversion` : ~100 avertissements aujourd'hui, trop bruyant par défaut ;
  - `DL_WARNINGS_AS_ERRORS` (OFF) ajoute `-Werror` ou `/WX`. Le build casse aujourd'hui uniquement sur `-Wshadow`, d'où OFF ;
  - `compile_commands.json` exporté par défaut.
- **`.github/dependabot.yml`** : `github-actions` et `pip` (`/`, `/tests`), hebdomadaire, groupés.
- **Job CI `lint`** (`continue-on-error: true`) :
  - `pre-commit run --all-files --show-diff-on-failure` ;
  - configuration CMake, puis `clang-tidy` 18 sur les unités de compilation de `src/` lues dans `compile_commands.json` ;
  - résumé des findings par check dans le *step summary*.

### Étape 2 – reformatage unique, puis job bloquant (après la pile de PR)
- Un commit `style: clang-format` (C++) et un commit `style: ruff format` + `ruff check --fix` (Python, corrections sûres seulement), **sans aucun autre changement**. Les goldens doivent rester identiques.
- Leurs SHA vont dans `.git-blame-ignore-revs`. GitHub l'utilise automatiquement ; en local : `git config blame.ignoreRevsFile .git-blame-ignore-revs`.
- Corriger à la main les findings ruff restants (`UP006`/`UP035` : `typing.List` → `list`, `PT018`, `E501`…).
- Retirer `continue-on-error` pour `pre-commit`. clang-tidy reste consultatif.

### Étape 3 – corrections clang-tidy progressives
Une PR par famille, chacune avec ses tests de non-régression. Chaque check passé à zéro entre dans `WarningsAsErrors`.
- **`atoi` / `atof` sur les identifiants et les poids** (`src/graph_friend_static.cpp:73,75,115,117,127`, `include/utils.hpp`, `src/hierarchy.cpp`) : remplacer par `std::strtoul` / `std::strtod` avec contrôle d'erreur, et refuser une ligne mal formée avec un message clair. Recoupe **06** (identifiants arbitraires et 64 bits) et **20e** (erreurs CLI propres).
- **`new` / `delete` bruts** (`Community::g`, `Community::community_graph`, `main.cpp`, `pybind_main.cpp`, `new char[]` + `strtok` dans le parseur) : `std::unique_ptr` / `std::string`, règle de cinq. Recoupe **20c** (destructeur sur pointeur non initialisé).
- **Rétrécissements** : `double → unsigned int` dans `get_weighted_*_neighbor`, à corriger par **18** ; `unsigned long → unsigned int` (`out_degree`/`in_degree` sur des degrés cumulés `unsigned long`, `nodes = adjacency_list.size()`, `outdegrees[nodes - 1]`) ; `unsigned int → int` dans les tableaux de communautés. À corriger avec **17** (graphes > 2³² arcs) : choisir un type d'index unique (`uint32_t` pour les nœuds, `uint64_t` pour les arcs).
- **`-Wshadow`** : paramètres de constructeur qui masquent les membres, dont `weighted` dans `Graph(vector<…>)`, **ignoré** (bug **20d**). Une fois à zéro, `DL_WARNINGS_AS_ERRORS=ON` dans un job CI.
- `misc-include-cleaner`, `modernize-use-nullptr`, `performance-unnecessary-value-param` : mécaniques, à faire en même temps que les fichiers touchés.

### Étape 4 – CodeQL
Activer **CodeQL, configuration par défaut**, dans *Settings → Code security* : C/C++, Python et Actions. Cela se fait dans les réglages du dépôt, **pas de workflow à maintenir**. Les alertes arrivent dans l'onglet *Security*.

## Tests de non-régression
- Étape 1 : aucun changement de comportement. `pytest` et `ctest` sont inchangés et le build par défaut ne casse pas (warnings sans `-Werror`). `actionlint` passe sur `ci.yml` et `wheels.yml`.
- Étape 2 : **goldens identiques à l'octet** après reformatage (`python tests/tools/regen_golden.py && git diff --exit-code tests/golden`), sur les 4 plateformes de la CI.
- Étape 3 : chaque correction est couverte par un test. Exemples : ligne mal formée ou identifiant > 2³¹ refusés avec un message clair (06) ; destructeur sans `run()` sous ASan (20c).

## Critères d'acceptation
- [ ] `pre-commit run --all-files` fonctionne en local, et le job `lint` tourne sur chaque PR sans la bloquer.
- [ ] `cmake -DDL_WARNINGS_AS_ERRORS=ON` et `-DDL_STRICT_WARNINGS=ON` disponibles et documentés ; le build par défaut est inchangé.
- [ ] Étape 2 : code reformaté en un commit référencé dans `.git-blame-ignore-revs`, et job `lint` bloquant pour pre-commit.
- [ ] Étape 3 : zéro finding `cert-err34-c`, `bugprone-narrowing-conversions` et `-Wshadow` ; ces checks passent en erreur.
- [ ] Étape 4 : CodeQL activé, aucune alerte haute ouverte.

## Plan de PR
- (a) **cette PR** : configurations, CMake, dependabot, job `lint` non bloquant et rapport de findings ;
- (b) après la fusion de la pile : reformatage clang-format, reformatage ruff, `.git-blame-ignore-revs`, job bloquant ;
- (c) une PR par famille de l'étape 3, coordonnées avec 06, 17, 18 et 20 ;
- (d) CodeQL : réglage du dépôt par le mainteneur.

## Hors périmètre
- Corriger les findings dans la PR (a).
- Reformater avant la fusion de la pile de PR.
- `mypy`/`pyright` sur le paquet Python : à revoir avec l'API de l'issue 07.
