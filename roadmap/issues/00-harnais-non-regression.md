# 00 – Mettre en place le harnais de tests de non-régression et la CI

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** : rien d'autre ne se merge avant |
| **Type / zone** | `tests`, `build` · toutes zones |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | — |
| **Bloque** | toutes les autres issues |
| **Issue GitHub** | [#15](https://github.com/nicolasdugue/DirectedLouvain/issues/15) |
| **Branche** | `tests/00-non-regression` |

## Problème
Le dépôt n'a aucun test automatisé ni CI. Chaque évolution prévue (packaging, nouvelle API, correctifs de modularité, Leiden, parallélisme) risque de modifier silencieusement les partitions ou les valeurs de Q_d, alors que des articles publiés s'appuient sur ces valeurs. Les segfaults rapportés (#1, #8, #13) n'auraient pas survécu à une CI avec sanitizers.

## Proposition
Figer le comportement actuel (`master` @ `90edb0f`) comme référence « v0 » et mettre en place les quatre niveaux de tests décrits dans [WORKFLOW.md §2](../WORKFLOW.md#2-stratégie-de-tests-de-non-régression).

## Mise en œuvre prévue
1. **Arborescence**
   ```
   tests/
     data/            # corpus figé (voir WORKFLOW §2.2) + README décrivant chaque graphe
     golden/          # JSON de référence générés
     tools/regen_golden.py
     tools/oracle.py  # Q_d recalculée en pur Python/NumPy (indépendante du C++)
     cpp/             # tests unitaires C++
     test_golden.py
     test_properties.py
     bench/
   ```
2. **Oracle indépendant** (`oracle.py`) : Q_d = Σ_c [ w_in(c)/m − γ · (d_out(c) · d_in(c)) / m² ] en NumPy. On le valide en le comparant à `networkx.community.modularity(G_directed, partition)` sur le corpus.
3. **Pilotage du binaire** : `regen_golden.py` lance `bin/community -f <graphe> -l -1 -s` (mode non aléatoire), puis parse `stdout` (format `.tree`) et `stderr` (Q_d), et sérialise le JSON. Tant que l'issue 08 n'est pas faite, le parsing du `.tree` vit dans `tests/tools/`.
4. **Tests golden** : pour chaque graphe × jeu d'options (`-s`, `-g 0.5`, `-g 2`, `-n` quand c'est applicable, partition initiale `-p`), on vérifie l'égalité exacte des partitions et Q_d à 1e-9.
5. **Tests de propriétés** : couverture des nœuds, identifiants d'origine, monotonie de Q_d entre niveaux, Q_d lib = Q_d oracle **sur γ = 1** (l'écart pour γ ≠ 1 est connu et figé, voir issue 01).
6. **Tests unitaires C++** : on introduit Catch2 (header-only, via `FetchContent`). Premiers tests sur `Graph` : degrés, `count_selfloops`, renumérotation, aller-retour `write`/`load` binaire.
7. **CI GitHub Actions** (`.github/workflows/ci.yml`) : Linux seulement dans un premier temps (Make actuel), avec un job sanitizers (ASan/UBSan). macOS et Windows arrivent avec l'issue 03.
8. **Templates** : déplacer `roadmap/templates/*` vers `.github/`.
9. **Documentation** : `tests/README.md` (comment lancer les tests, comment régénérer un golden et quand c'est légitime).

## Tests de non-régression
Cette issue **crée** la référence. On vérifie la reproductibilité de la référence elle-même : deux exécutions successives de `regen_golden.py` produisent des fichiers identiques (`git diff --exit-code`).

## Critères d'acceptation
- [ ] `pytest tests/` et `ctest` passent en local et en CI sur `master`.
- [ ] Au moins 10 graphes dans le corpus, dont ceux des issues GitHub #7 et #11.
- [ ] Le job sanitizers tourne. Les erreurs détectées sur le code existant sont **listées** dans de nouvelles issues, pas corrigées ici.
- [ ] Templates d'issue et de PR actifs dans `.github/`.

## Plan de PR
PR unique, ou deux PR si c'est trop gros : (a) corpus, oracle, goldens et pytest ; (b) Catch2 et CI.
Aucun changement de code dans `src/`, c'est un **invariant** de cette PR.

## Hors périmètre
Correction des bugs trouvés (issues dédiées). Tests de l'API Python (ils arrivent avec 06 et 07).
