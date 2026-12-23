# 02 – Seed explicite et reproductibilité des exécutions aléatoires

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** |
| **Type / zone** | `feature` · `cpp-core`, `cli`, `python` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00 |
| **Bloque** | 10 (multi-runs, consensus), tests statistiques, 16 |
| **Issue GitHub** | [#17](https://github.com/nicolasdugue/DirectedLouvain/issues/17) |
| **Branche** | `feat/02-seed` |

## Problème
En mode aléatoire, l'ordre de visite des nœuds est mélangé avec une graine tirée de l'horloge ([src/community.cpp:224](../../src/community.cpp)). Aucun résultat aléatoire n'est donc reproductible, alors que les articles de méthode qui utilisent DirectedLouvain comme baseline (DSCAN, MMDCD, DIGRAC…) font N runs et rapportent moyenne et écart-type. Seul le mode « non aléatoire » `-s` est reproductible, mais il introduit un biais d'ordre (igraph a corrigé ce même biais dans sa version 1.0).

Autre défaut : un nouveau `std::default_random_engine` est construit **à chaque appel** de `one_level()`. Ce moteur dépend de l'implémentation de la bibliothèque standard, donc les résultats diffèrent entre libstdc++, libc++ et MSVC, même à graine égale.

## Proposition
- Un générateur `std::mt19937_64` **membre** de `Community`, initialisé une fois avec un `seed` fourni ou tiré.
- Le seed effectivement utilisé est **toujours** rapporté (`stderr` en CLI, attribut `result.seed` en Python).
- Mélange portable : implémenter un Fisher–Yates local plutôt que `std::shuffle`, dont l'algorithme n'est pas spécifié par la norme. On obtient ainsi les mêmes résultats sur Linux, macOS et Windows.

## Mise en œuvre prévue
1. `Community(..., bool randomized, std::optional<uint64_t> seed)`. Pour rester en C++11, on utilise une surcharge plutôt que `optional`, ou on monte en C++17 (à décider dans la PR, voir aussi l'issue 03).
2. Membre `std::mt19937_64 rng` ; `one_level()` utilise `rng` ; ajout de `portable_shuffle(vector<int>&, rng&)`.
3. CLI : `--seed <uint64>` (forme courte `-S`). `-s` reste « ordre 0..n-1 sans mélange ».
4. Python : `Community(..., random=True, seed=None)`. Le seed retenu est exposé via `get_seed()`.
5. Doc : section « Reproductibilité ».

## Tests de non-régression
- `test_seed_determinism` : même seed, donc même partition et même Q, sur tout le corpus, sur les 3 OS (comparaison avec un golden partagé entre OS).
- `test_seed_variability` : 20 seeds différents sur `eu-core` donnent au moins 2 partitions distinctes. Cela garantit que l'aléa n'est pas cassé.
- Goldens en mode `-s` : **inchangés** (mode non aléatoire non touché).
- Nouveaux goldens `--seed 42` ajoutés.
- Test statistique (`-m slow`) : la distribution de Q_d sur 50 seeds reste comparable à celle de l'ancienne implémentation (test de Kolmogorov–Smirnov, p > 0.01). Il vérifie que le changement de générateur ne dégrade pas la qualité.

## Critères d'acceptation
- [ ] `--seed` en CLI et `seed=` en Python.
- [ ] Résultats identiques sur Linux, macOS et Windows pour un même seed (vérifié en CI après l'issue 03).
- [ ] Seed rapporté dans la sortie.

## Plan de PR
PR unique : tests → générateur membre → CLI → Python → doc.

## Hors périmètre
Multi-runs et consensus (10).
