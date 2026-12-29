# Workflow de développement : issues, PR et non-régression

Ce document fixe les règles communes à toutes les évolutions de la [roadmap](README.md).
Il s'applique à partir du moment où l'issue [00 – Harnais de non-régression](issues/00-harnais-non-regression.md) est mergée.

---

## 1. Une feature = une issue = une PR

| Étape | Règle |
|---|---|
| **Issue** | Créée sur GitHub à partir du fichier `roadmap/issues/NN-*.md` correspondant (titre, labels, priorité, critères d'acceptation). Le numéro GitHub obtenu est reporté dans l'en-tête du fichier. |
| **Branche** | `feat/NN-slug`, `fix/NN-slug`, `build/NN-slug` ou `docs/NN-slug`, créée depuis `master` à jour, ou depuis la branche de la PR précédente quand le travail en dépend (PR **empilées**, ordre de fusion dans l'issue [#51](https://github.com/nicolasdugue/DirectedLouvain/issues/51)). |
| **PR** | Une seule PR par issue, liée par `Closes #<num>`. Si l'issue est trop grosse, on la découpe en sous-issues **avant** de coder (chaque fichier d'issue propose déjà un découpage). |
| **Taille** | Viser moins de 500 lignes de diff hors fichiers de référence générés. Au-delà, découper. |
| **Commits** | Messages au format `type(scope): résumé` (`fix(modularity): ...`, `feat(python): ...`, `test: ...`, `build: ...`, `docs: ...`). L'historique doit rester lisible : on squash les commits de type « wip ». |
| **Merge** | Seulement si la CI est verte **et** après relecture par l'autre mainteneur (N. Dugué / A. Perez). Merge en « squash » ou « rebase » pour une PR isolée. Pour une PR empilée (une autre PR vise sa branche) : la recibler sur `master` juste avant, fusionner avec un **commit de fusion** (un squash ferait réapparaître tous ses commits dans la PR suivante, avec des conflits), et ne supprimer sa branche qu'après avoir reciblé la PR suivante (sinon GitHub ferme cette dernière). |

### Labels proposés
- Priorité : `P0-bloquant`, `P1-haute`, `P2-moyenne`, `P3-basse`, `P4-recherche`
- Type : `bug`, `feature`, `build`, `docs`, `tests`, `performance`
- Zone : `cpp-core`, `cli`, `python`, `viz`, `ecosystem`

### Milestones proposés
- `v1.0 – Fondations` (issues 00 à 03, et 18 à 20 trouvées par le harnais)
- `v1.1 – Python installable` (04, 06, 07, 08, 12)
- `v1.2 – Usage avancé et doc` (09, 10, 11, 14)
- `v1.3 – Écosystème et visualisation` (05, 13, 15)
- `v2.0 – Algorithmique` (16, 17)

---

## 2. Stratégie de tests de non-régression

L'objectif est que **toute PR prouve qu'elle ne change pas les résultats**, sauf si c'est précisément son but. Dans ce cas, le changement doit être explicite, justifié et visible dans le diff.

### 2.1 Les quatre niveaux de tests

| Niveau | Outil | Contenu | Quand |
|---|---|---|---|
| **Unitaires C++** | Catch2 ou GoogleTest via CMake/CTest | `Graph` (degrés, self-loops, CSR, renumérotation, I/O binaire), `Community` (gain, insert/remove, `modularity()`), parsing CLI | À chaque PR |
| **Golden / non-régression** | `pytest` piloté par un manifeste | Sur un corpus de graphes figé : nombre de niveaux, Q_d par niveau, partition exacte en mode **déterministe** (`-s`, puis `--seed` une fois l'issue 02 faite). Tolérance de 1e-9 sur Q_d. | À chaque PR |
| **Propriétés et oracles** | `pytest` + NetworkX + scikit-network | Q_d calculée par la lib = Q_d recalculée par un oracle Python indépendant sur la partition renvoyée. Invariants : la partition couvre tous les nœuds, les identifiants d'origine sont conservés, Q_d ne décroît pas d'un niveau à l'autre, Q_d ∈ [-1, 1]. | À chaque PR |
| **Statistiques** | `pytest -m slow` | En mode aléatoire avec N seeds, la distribution de Q_d (moyenne et écart-type) reste dans un intervalle de référence. Sert à détecter une régression de qualité lors des évolutions algorithmiques (16, 17). | Nightly et PR labellisées `cpp-core` |

### 2.2 Corpus de référence (`tests/data/`)
Les graphes sont petits, versionnés, et chacun a une raison d'être :
- `examples/graph.txt` et `examples/zachary-karate-club.txt` (déjà présents) ;
- un graphe **pondéré avec self-loops**, celui de l'issue GitHub #11 ;
- un graphe **à identifiants non contigus et grands** (8 chiffres), comme dans l'issue GitHub #7 ;
- un graphe à **nœud isolé en entrée ou en sortie** (puits ou source pur) ;
- un graphe d'un seul nœud, et un graphe sans arc ;
- deux graphes réels de taille moyenne : `eu-core` (≈1 000 nœuds) et `polblogs` (≈1 500 nœuds), déjà utilisés dans le notebook ;
- un LFR dirigé de 10 000 nœuds, généré une fois avec un seed fixé, pour le test de performance.

### 2.3 Fichiers de référence (« golden »)
- Rangés dans `tests/golden/<graphe>__<options>.json`. Contenu : version de la lib, options, `levels`, `modularity_per_level`, `partition_per_level` (identifiants d'origine).
- Générés par `tests/tools/regen_golden.py`, **jamais à la main**.
- **Toute modification d'un golden est un changement de comportement.** La PR doit le dire dans une section dédiée (voir le template), justifier chaque fichier touché et indiquer l'ampleur de l'écart (ΔQ_d, NMI entre ancienne et nouvelle partition).
- Le premier jeu de goldens est produit à partir du `master` actuel (commit `90edb0f`). C'est la référence « v0 » : les écarts connus (par exemple l'issue 01) y sont figés volontairement, puis corrigés explicitement.

### 2.4 Performance
- Un benchmark `tests/bench/` (LFR 10k, et LFR 1M en nightly) mesure le temps et la mémoire maximale.
- Une PR qui dégrade le temps de plus de 10 % ou la mémoire de plus de 10 % sur le LFR 10k doit le justifier.

### 2.5 CI (GitHub Actions)
- Matrice `ubuntu-latest`, `macos-latest`, `windows-latest` × Python 3.9 → 3.13 (Windows et macOS à partir de l'issue 03).
- Jobs : `build-cpp` → `ctest` → `pytest` (golden + propriétés) → `bench` (Linux seulement, rapport en commentaire).
- Sanitizers (`-fsanitize=address,undefined`) dans un job Linux dédié : ils auraient détecté les segfaults des issues GitHub #8 et #13.

---

## 3. Contenu attendu d'une PR

Voir [.github/PULL_REQUEST_TEMPLATE.md](../.github/PULL_REQUEST_TEMPLATE.md). En résumé :
1. **Contexte** : lien vers l'issue, problème résolu.
2. **Ce qui change** : liste des modifications par fichier ou module, choix de conception, alternatives écartées.
3. **Impact sur les résultats** : « aucun » (goldens inchangés) **ou** liste des goldens modifiés avec justification et métriques d'écart.
4. **Tests** : tests ajoutés, comment les lancer, sortie de la CI.
5. **Compatibilité** : changements d'API (CLI, C++, Python), dépréciations, entrée dans le CHANGELOG.
6. **Documentation** : README, docs et docstrings mis à jour.
7. **Checklist** cochée.

## 4. Définition de « terminé » (commune à toutes les issues)
- [ ] Critères d'acceptation de l'issue remplis.
- [ ] CI verte sur toute la matrice.
- [ ] Nouveaux tests présents, et qui échouent sur `master` quand il s'agit d'un bug.
- [ ] Goldens inchangés, ou modifiés avec justification.
- [ ] Documentation et `CHANGELOG.md` à jour.
- [ ] Relecture par l'autre mainteneur.
