# 20 – Crashs et comportements indéfinis détectés par le harnais

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** (`-p` est une option documentée et toujours cassée) |
| **Type / zone** | `bug` · `cpp-core`, `cli` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00 |
| **Issue GitHub** | [#35](https://github.com/nicolasdugue/DirectedLouvain/issues/35) — (lien probable avec #13) |
| **Branche** | `fix/20-crashes` (découpable en une PR par point) |

## Problèmes (tous reproduits par un test)
| # | Bug | Localisation | Test qui le fige |
|---|---|---|---|
| a | **`-p` (partition initiale) : segfault systématique.** `init_partition` est appelée dans `run()` **avant** l'allocation de `community_graph`, qu'elle utilise via `list_neighboring_communities`. De plus, `init_attributes()` est rappelée juste après et réinitialiserait la partition chargée. | `src/community.cpp:333-335`, `:60` | `cases.json` : `karate_weighted_partition` (`expect: crash`) |
| b | **Graphe vide : segfault** (`outdegrees[nodes - 1]` avec `nodes = 0`). **Corrigé** (branche `fix/20-input-robustness`) : erreur explicite « contains no arc ». | `src/graph_friend_static.cpp:166` | `test_cli.py::test_malformed_input_is_a_clean_error` |
| c | **Propriété mémoire de `Community`** (corrigé, branche `fix/20c-community-ownership`). (1) **`~Community()` sans `run()`** : `delete` d'un pointeur `community_graph` non initialisé (comportement indéfini). Cause probable de segfaults côté Python, à rapprocher de l'issue GitHub #13. (2) **`run()` appelé deux fois sur le même objet** : fuite du dernier graphe agrégé (480 octets par `run()` supplémentaire sur `karate_weighted.txt` d'après LSan ; depuis Python, +10 Kio par appel sur `eu_core.txt`). De plus, `levels` n'était pas vidé, donc `get_level()` renvoyait toujours les niveaux du premier `run()`. Le générateur n'était pas non plus réamorcé, si bien que le même seed ne donnait pas le même résultat. (3) **Copie implicite** : `Community c2 = c;` partageait les pointeurs propriétaires `g` et `community_graph` (double `delete`). | `src/community.cpp:42-45`, `:145`, `:355`, `include/community.hpp:41-42` | `cpp/test_community.cpp` `[ownership]`, `test_python_binding.py::test_run_twice_on_the_same_object` |
| d | **Constructeurs par liste d'adjacence** (`Graph(vector<vector<...>>)`) : le paramètre `weighted` est ignoré et `this->weighted` n'est jamais initialisé (comportement indéfini). | `src/graph.cpp:46-81` | `cpp/test_graph.cpp` `[.known-bug]` |
| e | **CLI** : fichier absent → `abort` sur un `assert` ; `-f` sans valeur → `std::out_of_range` ; `-g`, `-q`, `-l` sans valeur → ignorés silencieusement. Valeurs manquantes corrigées par le parseur (issue 03) ; fichier absent **corrigé** (branche `fix/20-input-robustness`). | `include/utils.hpp`, `src/graph_friend_static.cpp:55` | `test_cli.py::test_missing_input_file_is_a_clean_error` |
| g | **Lecture des entrées** (corrigé, branche `fix/20-input-robustness`, découvert en relisant les PR). (1) **Poids séparés par des tabulations ignorés** : après le premier champ, `strtok` ne coupait que sur les espaces, si bien que `0\t1\t5` était lu sans poids. (2) **Lignes mal formées** : seul un `assert` les rejetait. En Release (build CMake par défaut), une ligne `1` réutilisait la destination de la ligne précédente, et le graphe était faux en silence. `atoi`/`atof` acceptaient aussi `abc` (lu 0), `-1` et `0,5`. (3) **Fichier `-p` absent** : ignoré en Release. (4) **Boucles répétées** : `count_selfloops` ne comptait que la première copie. La trace `-v` partait donc d'une valeur fausse (−7/81 au lieu de 2/81) ; la modularité finale restait juste. (5) **Options numériques** : `-g 0,5` lançait le calcul avec γ = 0 sans message, `-g abc` donnait 0, et `-l 99999999999` dépassait la capacité d'`atoi`. | `src/graph_friend_static.cpp`, `src/graph.cpp:184`, `include/utils.hpp` | `test_cli.py` (section *input errors*), `cpp/test_graph.cpp` `[parsing]`, `test_python_binding.py::test_input_errors_are_python_exceptions` |
| f | `print_level` / `get_level` hors bornes : `assert` seulement (rien en Release), donc segfault (issue GitHub #13) | `src/community.cpp:311` | à ajouter avec l'issue 06 |

## Mise en œuvre prévue
- **a** : dans `run()`, allouer `community_graph` et initialiser les attributs **avant** `init_partition`. Lire la partition avec les **labels d'origine**, en passant par la table de correspondance : aujourd'hui, l'ID lu est utilisé comme indice interne. Rejeter les nœuds inconnus avec un message clair. Ajouter des goldens `-p` (partition triviale = même résultat que sans `-p` ; partition optimale = point fixe).
- **b** (fait) : graphe sans arc → erreur explicite (`std::invalid_argument`, exit 1, `ValueError` en Python), documentée dans le README.
- **c** (fait) : `g` et `community_graph` deviennent des `std::unique_ptr<Graph>` (nuls tant que `run()` n'a pas été appelé). La copie et l'affectation par copie sont supprimées (`= delete`). Au début de `run()`, `levels` est vidé et le générateur est réamorcé avec le seed : un second `run()` donne exactement le même résultat que le premier, ou qu'un objet neuf. L'API publique est inchangée, et `get_graph()` renvoie toujours un `const Graph*`.
- **d** : initialiser `weighted` depuis le paramètre ; vérifier la cohérence avec les poids fournis.
- **e** : vérifier l'existence et la lisibilité du fichier avant lecture, et contrôler les arguments manquants. Remplacer les `assert` d'entrée par des erreurs (exceptions converties en `exit(1)` dans `main`). Se coordonner avec l'issue 03 si le parseur CLI est remplacé.
- **g** (fait) : un seul analyseur de ligne (`parse_arc_line`) pour les deux passes de lecture. Les séparateurs sont espaces, tabulations et `\r`. Les lignes vides et `#`/`%` sont ignorées. Les identifiants sont lus par `strtoull` avec contrôle de bornes, les poids par `strtod`, qui doivent être finis et ≥ 0. Une erreur lève `std::invalid_argument` (« fichier:ligne: message ») ; un fichier illisible lève `std::runtime_error`. `main` affiche `Error: ...` et sort avec 1. `count_selfloops` additionne toutes les copies. `-q` et `-g` sont lus par `strtod` (nombre entier de la valeur, ≥ 0), `-l` par `strtoull` (≤ `INT_MAX`). Aucun golden n'est modifié ; le cas `empty_graph` (`expect: crash`) devient un test d'erreur.
- **f** : `std::out_of_range` (traduite en `IndexError` côté Python, issue 06).

## Tests de non-régression
- Chaque test listé ci-dessus perd son marqueur (`expect: crash`, `xfail`, `[.known-bug]`) et devient un test normal.
- Tous les autres goldens **inchangés**.
- Le job sanitizers reste vert, et les tests `[.known-bug]` sont réintégrés dans la suite par défaut.

## Critères d'acceptation
- [ ] Plus aucun test caché ou en `expect: crash` pour ces points.
- [ ] `-p` fonctionne et est couvert par des goldens.
