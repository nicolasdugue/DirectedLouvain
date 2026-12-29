# Tests de non-régression

Stratégie complète : [roadmap/WORKFLOW.md §2](../roadmap/WORKFLOW.md#2-stratégie-de-tests-de-non-régression).

## Lancer les tests

```bash
cmake -B build -DDL_BUILD_TESTS=ON -DDL_BUILD_PYTHON=ON   # CLI, module Python, tests C++
cmake --build build -j
pip install -r tests/requirements.txt
pytest                                 # golden + propriétés + CLI + oracle + module Python (~5 s)
pytest -m slow                         # tests statistiques (nightly en CI)
ctest --test-dir build --output-on-failure   # tests unitaires C++ (Catch2, téléchargé par CMake)
```

Le binaire testé est cherché dans `bin/` (wrapper `make`, déprécié) puis dans `build/bin/`.
Sans `-DDL_BUILD_PYTHON=ON`, les tests du module Python sont ignorés. Sanitizers :
`cmake -B build-asan -DCMAKE_BUILD_TYPE=Debug -DDL_SANITIZE=ON -DDL_BUILD_TESTS=ON`.

Tester un autre binaire (par exemple compilé avec sanitizers) : `DL_COMMUNITY_BIN=/chemin/vers/community pytest`.

## Organisation

| Fichier | Rôle |
|---|---|
| `cases.json` | Manifeste des cas golden : graphe, options CLI (`-s` déterministe, ou `-S <seed>`), type de sortie, `expect: crash` pour les bugs connus figés |
| `golden/<id>.stdout` | Sortie standard exacte de référence (comparée octet pour octet) |
| `golden/<id>.json` | Résumé lisible : niveaux, Q rapportée, Q de l'oracle par niveau, tailles. C'est ce qu'on relit dans une PR |
| `golden/_meta.json` | Commit qui a produit les références |
| `test_golden.py` | Le binaire reproduit exactement les goldens |
| `test_properties.py` | Invariants : couverture des nœuds, Q rapportée = oracle, Q non décroissante, cohérence des options `-l`, `-n`, `-r`, cache `.bin`, mode aléatoire |
| `test_oracle.py` | L'oracle Python est lui-même validé contre NetworkX et des calculs à la main |
| `test_cli.py` | Contrat de la ligne de commande |
| `test_known_bugs.py` | Bugs algorithmiques connus, en `xfail(strict=True)` |
| `tools/oracle.py` | Modularité dirigée de référence, indépendante du C++ |
| `tools/dlcli.py` | Lancement du binaire (sur une copie des données) et parsing de `.tree` / stderr |
| `tools/regen_golden.py` | Seul moyen légitime de produire les goldens |
| `tools/gen_sbm.py` | Générateur déterministe de graphes à partition plantée |
| `cpp/` | Tests unitaires Catch2 de `Graph` et `Community` |
| `data/` | Corpus figé, décrit dans [data/README.md](data/README.md) |

## Quand régénérer les goldens ?

**Uniquement quand une PR change volontairement le comportement** (correction de bug, nouvel algorithme…) :

```bash
python tests/tools/regen_golden.py               # tous les cas
python tests/tools/regen_golden.py karate_weighted issue11_selfloops   # certains cas
git diff tests/golden/*.json                     # à relire et à justifier dans la PR
```

La PR liste chaque golden modifié avec ΔQ_d et la NMI ancienne/nouvelle partition (voir le template de PR). La CI vérifie que les goldens sont reproductibles : régénérés sur la PR, ils ne doivent pas changer.

## Bugs connus figés (master @ 90edb0f)

Ils sont **documentés, pas corrigés** par l'issue 00. Chacun est verrouillé par un test qui devient rouge dès que le bug est corrigé, ce qui oblige la PR de correction à mettre le test à jour explicitement :

| Bug | Où c'est figé | Issue de roadmap |
|---|---|---|
| Le cache `.bin` perd l'information « pondéré » : un graphe pondéré relu depuis `.bin` est traité comme non pondéré | `test_properties.py::test_binary_cache_roundtrip[karate_weighted]`, `cpp` `[!shouldfail]` | [19](../roadmap/issues/19-format-bin-pondere.md) |
| `-p` (partition initiale) : segfault systématique | `cases.json` (`expect: crash`) | [20](../roadmap/issues/20-crashs-robustesse.md) |
| Graphe vide : segfault | `cases.json` (`expect: crash`) | 20 |
| `~Community()` sans `run()` : `delete` d'un pointeur non initialisé | `cpp` `[.known-bug]` (caché, comportement indéfini) | 20 |
| Constructeurs par liste d'adjacence : `weighted` non initialisé | `cpp` `[.known-bug]` | 20 |
| CLI : fichier absent fait un `abort` (ou un segfault en Release). `-f` / `-g` sans valeur : corrigés par l'issue 03 | `test_cli.py` (xfail) | 20 |

Corrigés depuis (le test reste, sans marqueur, comme test de non-régression) :

| Bug | Test | Issue de roadmap |
|---|---|---|
| Poids tronqués en `unsigned int` (`Graph::get_weighted_*_neighbor`) : poids < 1 ignorés, poids non entiers faussés | `test_known_bugs.py`, `test_properties.py` (verbose issue11, invariance d'échelle des poids), `cpp/test_graph.cpp` | [18](../roadmap/issues/18-troncature-poids.md) |
