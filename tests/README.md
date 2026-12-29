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
| `tools/gen_sbm.py` | Générateurs déterministes de graphes à partition plantée (dense pour le corpus, creux et à degrés hétérogènes pour les benchmarks) |
| `bench/bench.py` | Temps et pic mémoire du binaire `community` seul |
| `bench/compare_speed.py` | Temps comparés à NetworkX, scikit-network, igraph et leidenalg (voir [Benchmarks](#benchmarks)) |
| `test_bench_tools.py` | Générateur creux, Q_d vectorisée = oracle, exécution rapide de `compare_speed.py` |
| `cpp/` | Tests unitaires Catch2 de `Graph` et `Community` |
| `data/` | Corpus figé, décrit dans [data/README.md](data/README.md) |

## Benchmarks

`bench/compare_speed.py` compare les temps de DirectedLouvain (module Python et CLI) aux
implémentations Python qui optimisent la même modularité dirigée Q_d :

| Méthode | Librairie | Algorithme |
|---|---|---|
| `directedlouvain`, `directedlouvain-cli` | ce dépôt | Louvain dirigé (C++) |
| `networkx` | `nx.community.louvain_communities` sur un `DiGraph` | Louvain (Python pur) |
| `scikit-network` | `Louvain(modularity="dugue")` | Louvain (Cython) |
| `igraph-leiden` | `community_leiden`, CPM avec forces sortantes et entrantes, résolution 1/m | Leiden (C) |
| `leidenalg` | `find_partition(ModularityVertexPartition)` | Leiden (C++) |

```bash
pip install -r tests/requirements.txt matplotlib     # matplotlib : seulement pour --plot
python tests/bench/compare_speed.py                  # eu_core, polblogs, SBM 10k et 100k ; 3 graines
python tests/bench/compare_speed.py --graphs eu_core.txt sbm:10k sbm:100k sbm:1M --repeat 5 \
    --json bench.json --markdown bench.md --plot bench.png
python tests/bench/compare_speed.py --graphs /chemin/vers/arcs.txt --methods directedlouvain igraph-leiden
```

Protocole (détails dans l'en-tête du script) :

- **Un processus neuf par exécution.** Il y a un délai maximal (`--timeout`) et un plafond mémoire (`--memory-limit`). Une méthode qui échoue n'est pas relancée sur les graphes plus grands.
- **Deux temps distincts :**
  - *prep* : du fichier d'arcs au graphe en mémoire de la librairie ;
  - *algo* : l'appel de détection seul, en médiane sur les graines.
- **Qualité recalculée.** Pour chaque partition, Q_d est recalculée par le même code NumPy, afin de comparer aussi la qualité.
- **Un seul fil.** Toutes les méthodes sont séquentielles, et les pools OpenMP et BLAS sont limités à `--threads` (1 par défaut).
- **Critères d'arrêt par défaut**, listés dans le rapport :
  - Leiden fait 2 itérations, comme dans igraph et leidenalg. `--leiden-iterations -1` itère jusqu'à stabilité, ce qui est plusieurs fois plus lent sur les grands graphes ;
  - le module Python s'arrête à `precision=1e-4` et la CLI à `-q 1e-6`. `--dl-precision` aligne les deux.
- **Graphes `sbm:N`.** Ce sont des SBM dirigés à degrés hétérogènes (exposant 2,5, blocs de 200 nœuds, 8 arcs sortants internes et 2 externes en moyenne). Ils sont générés une fois et gardés dans `--cache-dir`.
- **Pas de fichier `.bin` dans le corpus.** DirectedLouvain écrit `<graphe>.bin` à côté de chaque fichier texte qu'il lit. C'est compté dans son *prep*, mais l'écriture se fait dans un répertoire temporaire, jamais à côté du fichier d'origine.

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
