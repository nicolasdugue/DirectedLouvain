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
| b | **Graphe vide : segfault** (`outdegrees[nodes - 1]` avec `nodes = 0`) | `src/graph_friend_static.cpp:166` | `cases.json` : `empty_graph` |
| c | **`~Community()` sans `run()`** : `delete` d'un pointeur `community_graph` non initialisé (comportement indéfini). Cause probable de segfaults côté Python, à rapprocher de l'issue GitHub #13. | `src/community.cpp:42-45` | `cpp/test_community.cpp` `[.known-bug]` |
| d | **Constructeurs par liste d'adjacence** (`Graph(vector<vector<...>>)`) : le paramètre `weighted` est ignoré et `this->weighted` n'est jamais initialisé (comportement indéfini). | `src/graph.cpp:46-81` | `cpp/test_graph.cpp` `[.known-bug]` |
| e | **CLI** : fichier absent → `abort` sur un `assert` ; `-f` sans valeur → `std::out_of_range` ; `-g`, `-q`, `-l` sans valeur → ignorés silencieusement | `include/utils.hpp`, `src/graph_friend_static.cpp:55` | `test_cli.py` (xfail) |
| f | `print_level` / `get_level` hors bornes : `assert` seulement (rien en Release), donc segfault (issue GitHub #13) | `src/community.cpp:311` | à ajouter avec l'issue 06 |

## Mise en œuvre prévue
- **a** : dans `run()`, allouer `community_graph` et initialiser les attributs **avant** `init_partition`. Lire la partition avec les **labels d'origine**, en passant par la table de correspondance : aujourd'hui, l'ID lu est utilisé comme indice interne. Rejeter les nœuds inconnus avec un message clair. Ajouter des goldens `-p` (partition triviale = même résultat que sans `-p` ; partition optimale = point fixe).
- **b** : graphe sans arc → résultat trivial (chaque nœud seul, Q = 0) ou erreur explicite. On choisit l'erreur explicite et on la documente.
- **c** : `community_graph = nullptr` dans les constructeurs, ou mieux `std::unique_ptr`. Règle de cinq (copie interdite).
- **d** : initialiser `weighted` depuis le paramètre ; vérifier la cohérence avec les poids fournis.
- **e** : vérifier l'existence et la lisibilité du fichier avant lecture, et contrôler les arguments manquants. Remplacer les `assert` d'entrée par des erreurs (exceptions converties en `exit(1)` dans `main`). Se coordonner avec l'issue 03 si le parseur CLI est remplacé.
- **f** : `std::out_of_range` (traduite en `IndexError` côté Python, issue 06).

## Tests de non-régression
- Chaque test listé ci-dessus perd son marqueur (`expect: crash`, `xfail`, `[.known-bug]`) et devient un test normal.
- Tous les autres goldens **inchangés**.
- Le job sanitizers reste vert, et les tests `[.known-bug]` sont réintégrés dans la suite par défaut.

## Critères d'acceptation
- [ ] Plus aucun test caché ou en `expect: crash` pour ces points.
- [ ] `-p` fonctionne et est couvert par des goldens.
