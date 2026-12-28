# 01 – Clarifier et corriger le calcul de modularité (γ et self-loops, issue GitHub #11)

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** (justesse des résultats publiés) |
| **Type / zone** | `bug` · `cpp-core` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00, 18 |
| **Bloque** | 07 (`modularity(G, partition)`), 10 (balayage de γ), 12 (métriques) |
| **Issue GitHub** | [#16](https://github.com/nicolasdugue/DirectedLouvain/issues/16) — à rattacher à **#11** (ouverte depuis 2023) |
| **Branche** | `fix/01-modularity` |

## Problème
Deux points distincts :

1. **γ est ignoré dans la valeur rapportée.** `Community::modularity()` ([src/community.cpp:91](../../src/community.cpp)) calcule `Σ in/m − (out/m)·(in/m)` **sans γ**, alors que le gain utilisé pendant l'optimisation l'inclut ([src/community_friend_static.cpp:44-53](../../src/community_friend_static.cpp)). Avec `-g ≠ 1`, la valeur affichée n'est pas la fonction réellement optimisée. Les seuils de convergence `-q` comparent donc des quantités incohérentes, et la monotonie de Q entre niveaux peut sembler violée.
2. **Self-loops, issue GitHub #11.** Sur un graphe non orienté symétrisé, le Q initial diffère de celui du Louvain de Blondel *et al.* À la lecture du code, `build_map` ajoute bien le self-loop dans `LOUT` **et** `LIN` (une fois chacun). En dirigé, la convention « un arc u→u compte 1 en d_out et 1 en d_in » est correcte. Le Louvain non orienté, lui, compte une boucle **deux fois** dans le degré. L'écart vient donc probablement d'une **différence de convention**, pas d'un bug. Il faut le démontrer, puis le documenter ou offrir une option.

> **Mise à jour après l'issue 00** : sur `master`, la modularité **initiale** du graphe de #11 vaut −0,172653, soit **exactement** la valeur du Louvain de Blondel *et al.* et de l'oracle (test C++ `modularity of the singleton partition`). La convention des self-loops est donc cohérente. L'écart observé par le rapporteur vient très probablement de la **troncature des poids** (le graphe de #11 a des poids 2.5) : traiter l'issue [18](18-troncature-poids.md) d'abord, puis vérifier si #11 est entièrement expliquée.

## Proposition
- Exposer **deux quantités nommées** : la modularité dirigée standard Q_d (γ = 1, référence pour les articles) et la qualité généralisée Q_d^γ (la fonction effectivement optimisée).
- Trancher sur les self-loops avec un calcul à la main publié dans la doc, et répondre sur #11.

## Mise en œuvre prévue
1. **Tests rouges d'abord** (sur `master`, ils doivent échouer) :
   - `test_modularity_gamma` : pour γ ∈ {0.5, 1, 2}, la quantité optimisée rapportée = oracle Q_d^γ ;
   - `test_issue11_selfloops` : graphe de #11, valeur calculée à la main (détail dans `tests/data/issue11.md`), comparée à l'oracle et à `networkx.community.modularity` en dirigé.
2. **C++** :
   - `double Community::modularity(double gamma) const` ; `modularity()` = `modularity(1.0)`, pour ne pas casser l'API ;
   - `quality()` = `modularity(this->gamma)` ;
   - `one_level()` et `run()` utilisent `quality()` pour leurs critères d'arrêt ;
   - `main.cpp` affiche `modularity (gamma=1)` et `quality (gamma=g)` sur `stderr`.
3. **Self-loops** : si l'analyse confirme la convention, on ajoute la section « Conventions » dans la doc (dirigé vs non orienté symétrisé, et pourquoi Q diffère du Louvain non orienté sur un graphe symétrisé) et on répond sur #11. Si un bug réel apparaît (par exemple un self-loop compté deux fois après agrégation dans `partition_to_graph`), on le corrige ici avec un test.
4. **Agrégation** : test spécifique qui vérifie que Q_d est identique avant et après `partition_to_graph()` pour une même partition (invariance de l'agrégation, très sensible aux self-loops).

## Tests de non-régression
- Goldens **γ = 1** : **inchangés** (attendu, puisque l'optimisation n'est pas modifiée).
- Goldens **γ ≠ 1** : la valeur Q rapportée change. Les **partitions** peuvent changer uniquement si les critères d'arrêt `-q` sont touchés. Chaque golden modifié est listé dans la PR avec ΔQ et la NMI ancienne/nouvelle partition.

## Critères d'acceptation
- [ ] Q_d lib = oracle à 1e-9 pour tout γ sur tout le corpus.
- [ ] Invariance de Q_d par agrégation testée.
- [ ] Section « Conventions de modularité » dans la doc.
- [ ] Réponse argumentée sur l'issue GitHub #11, qu'on peut alors fermer.

## Plan de PR
Commit 1 : tests rouges (`test:`). Commit 2 : fix γ (`fix(modularity):`). Commit 3 : doc et éventuel fix self-loops. Mise à jour des goldens dans un commit séparé pour faciliter la relecture.

## Hors périmètre
Nouvelle API Python `modularity(G, partition)` (07).
