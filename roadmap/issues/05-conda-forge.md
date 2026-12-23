# 05 – Distribution conda-forge

| Champ | Valeur |
|---|---|
| **Priorité** | **P3 – basse** |
| **Type / zone** | `build` · `ecosystem` |
| **Milestone** | v1.3 – Écosystème et visualisation |
| **Dépend de** | 04 (sdist publié sur PyPI) |
| **Issue GitHub** | [#20](https://github.com/nicolasdugue/DirectedLouvain/issues/20) |
| **Branche** | — (PR sur `conda-forge/staged-recipes`, pas dans ce dépôt) |

## Problème
Une partie importante des utilisateurs (biologie et neurosciences : réseaux de gènes, connectomes, EEG) travaille dans des environnements conda ou mamba. Ils mélangent mal les paquets pip compilés avec ceux de conda.

## Proposition
Une recette conda-forge construite à partir du sdist PyPI, qui fournit `directedlouvain` (module Python) et les exécutables `community` et `hierarchy`.

## Mise en œuvre prévue
1. Générer une recette avec `grayskull pypi directedlouvain`, puis l'ajuster : `cmake`, `ninja`, `pybind11`, `scikit-build-core` en build ; `numpy` en run ; tests d'import et `community -h`.
2. Ouvrir la PR sur `conda-forge/staged-recipes` ; mainteneurs de la recette : N. Dugué et A. Perez.
3. Une fois acceptée, le feedstock est mis à jour automatiquement (bot) à chaque release PyPI.
4. Dans ce dépôt : ajouter la ligne `conda install -c conda-forge directedlouvain` au README (petite PR `docs/05-conda`).

## Tests de non-régression
Les tests du feedstock (`test.commands`) lancent un sous-ensemble des goldens embarqués dans le sdist (`tests/golden/` inclus via `MANIFEST` ou la config sdist de scikit-build-core).

## Critères d'acceptation
- [ ] `conda install -c conda-forge directedlouvain` fonctionne sur les 3 OS.
- [ ] Le sdist PyPI contient les tests nécessaires.

## Hors périmètre
Homebrew, Spack, Debian (à réévaluer selon la demande).
