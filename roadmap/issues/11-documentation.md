# 11 – Site de documentation, tutoriels par domaine, CITATION.cff, CHANGELOG

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** (à faire progressivement : chaque issue met à jour la doc, celle-ci pose le socle) |
| **Type / zone** | `docs` |
| **Milestone** | v1.2 – Usage avancé et doc (socle dès v1.1) |
| **Dépend de** | 03 (génération en CI), 07 (API à documenter) |
| **Issue GitHub** | [#26](https://github.com/nicolasdugue/DirectedLouvain/issues/26) — (répond à #4, #5, #12) |
| **Branche** | `docs/11-site` |

## Problème
- Le seul support est le README ; le Doxygen HTML est versionné dans `docs/html/` et obsolète.
- Les questions récurrentes des issues : comment lancer, comment faire du dirigé pondéré, comment utiliser depuis Python.
- Certains articles affirment à tort que Louvain est « mal défini en dirigé » (Venmo 2020) ou qu'il « ne distingue pas la direction » (ICRA 2022) : il faut un argumentaire accessible.
- Aucune citation automatique : GitHub et Zenodo ne proposent pas le BibTeX.

## Proposition
Site **MkDocs Material + mkdocstrings** (ou Sphinx + furo), publié sur GitHub Pages ou Read the Docs :
1. **Démarrage** : installation (pip, conda, source), premier calcul en 5 lignes (CLI et Python).
2. **Guide** : formats d'entrée, pondéré/non pondéré, γ, seed et reproductibilité, hiérarchie, multi-runs, conventions de modularité (issue 01).
3. **Pourquoi le dirigé compte** : synthèse vulgarisée de Dugué & Perez 2022, exemple jouet où le non orienté échoue, et comparaison avec NetworkX, scikit-network, Infomap et Leiden.
4. **Tutoriels par domaine** (notebooks exécutés en CI via `mkdocs-jupyter` ou `nbsphinx`) : réseau commercial (instantanés annuels), flux de mobilité origine–destination, réseau de régulation de gènes (annotation des modules), réseau social de retransmission (filtrage par taille).
5. **Référence API** générée depuis les docstrings (Python) et Doxygen (C++), lui aussi généré en CI.
6. **Galerie** de figures (issues 14 et 15).
7. `CITATION.cff` (Physica A 2022 et rapport 2015), DOI Zenodo par release, `CHANGELOG.md` (format Keep a Changelog), `CONTRIBUTING.md` qui reprend [WORKFLOW.md](../WORKFLOW.md).

## Mise en œuvre prévue
1. Supprimer `docs/html/` du dépôt (fait ou préparé dans l'issue 03) ; `docs/` devient la source du site.
2. Workflow `docs.yml` : build à chaque PR (liens cassés et notebooks en échec font échouer la CI), déploiement sur `master`.
3. Rédaction incrémentale : chaque PR de feature doit ajouter sa page (règle de la définition de « terminé »).
4. README raccourci : pitch, installation, exemple minimal, citation, lien vers la doc.

## Tests de non-régression
- Tous les exemples de code de la doc sont exécutés (`pytest --doctest-glob="*.md"` ou exécution des notebooks).
- Vérification des liens (`mkdocs build --strict`, `lychee`).
- Les tutoriels comparent leurs sorties à des valeurs attendues, pour détecter une dérive silencieuse.

## Critères d'acceptation
- [ ] Site en ligne, construit automatiquement.
- [ ] Bouton « Cite this repository » actif sur GitHub.
- [ ] Au moins 2 tutoriels par domaine exécutés en CI.
- [ ] `CHANGELOG.md` en place.

## Plan de PR
- (a) socle : MkDocs, CI, `CITATION.cff`, `CHANGELOG`, `CONTRIBUTING` ;
- (b) guides ;
- (c) tutoriels.
