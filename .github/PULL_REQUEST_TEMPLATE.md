
## Contexte
Closes #<numéro>. Fichier de roadmap : `roadmap/issues/NN-....md`

<!-- Quel problème cette PR résout-elle ? Pour qui ? -->

## Ce qui change
<!-- Par module : cpp-core / cli / python / build / docs. Choix de conception et alternatives écartées. -->
-

## Impact sur les résultats
- [ ] **Aucun** : aucun fichier de `tests/golden/` n'est modifié.
- [ ] **Changement voulu** : goldens modifiés listés ci-dessous.

| Golden | ΔQ_d (dernier niveau) | Δ nb niveaux | NMI ancienne/nouvelle partition | Justification |
|---|---|---|---|---|
| | | | | |

## Tests
<!-- Tests ajoutés (unitaires, golden, propriétés), et pour un bug, preuve qu'ils échouent sur master. -->
- 
- Commandes : `ctest --test-dir build` · `pytest tests/`

## Performance
<!-- Obligatoire si cpp-core est touché : temps et mémoire sur le LFR 10k, avant et après. -->

## Compatibilité
- [ ] Pas de changement d'API
- [ ] Changement d'API (CLI / C++ / Python) décrit, avec dépréciation si nécessaire

## Checklist
- [ ] CI verte (Linux / macOS / Windows)
- [ ] Docs, README et docstrings à jour
- [ ] `CHANGELOG.md` à jour
- [ ] Relecture par l'autre mainteneur
