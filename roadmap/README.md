# Roadmap DirectedLouvain

Évolutions préparées à partir de deux sources :
- **les usages de la librairie dans la littérature** : environ 150 articles citant Dugué & Perez 2015/2022, dans les domaines mobilité, commerce, finance, biologie, neurosciences, réseaux sociaux, et dans des articles de méthode ;
- **les issues GitHub** #1 à #13.

Chaque fichier de [`issues/`](issues/) deviendra **une issue GitHub, traitée par une PR dédiée**, selon les règles de [WORKFLOW.md](WORKFLOW.md). Ces règles incluent la stratégie de **tests de non-régression**, qui conditionne tout le reste.

## Constats qui motivent la roadmap
1. **La méthode est adoptée, le code beaucoup moins.** NetworkX (`louvain_communities` en dirigé) et scikit-network (`modularity='dugue'` par défaut) implémentent votre gain, et un port R est apparu. Les utilisateurs non informaticiens passent par eux, faute de `pip install`.
2. **La justesse n'est pas protégée** : pas de tests ni de CI ; γ est ignoré dans la valeur de modularité rapportée ; l'issue #11 est ouverte depuis 2023 ; les segfaults #8 et #13. Le harnais de l'issue 00 a révélé en plus que **les poids non entiers sont tronqués** (18) et que **le cache `.bin` perd les poids** (19).
3. **Les usages réels sont répétitifs** : graphe pondéré → niveau final → filtrage par taille → annotation ou figure → comparaison temporelle. Les articles de méthode ajoutent multi-runs, Q_d d'une partition arbitraire et NMI/ARI.

## Tableau de bord

> **Où en est-on ?** L'ordre de fusion des PR et l'état de chaque issue sont tenus à jour dans l'issue épinglée [#51](https://github.com/nicolasdugue/DirectedLouvain/issues/51), qui fait foi.
> - Ce tableau est trié par **priorité** (P0 en tête), pas dans l'ordre de traitement : voir « Ordre de mise en œuvre » plus bas.
> - La ligne « Branche » de chaque fiche donne le nom **prévu**. La branche et la PR n'existent qu'une fois le travail commencé ; il n'y a rien à créer à la main.

| # | GitHub | Évolution | Priorité | Zone | Dépend de | Milestone |
|---|---|---|---|---|---|---|
| [00](issues/00-harnais-non-regression.md) | [#15](https://github.com/nicolasdugue/DirectedLouvain/issues/15) | Harnais de non-régression et CI | **P0** | tests, build | — | v1.0 |
| [18](issues/18-troncature-poids.md) | [#33](https://github.com/nicolasdugue/DirectedLouvain/issues/33) | **Poids tronqués en entiers pendant l'optimisation** (trouvé par 00) | **P0** | cpp-core | 00 | v1.0 |
| [19](issues/19-format-bin-pondere.md) | [#34](https://github.com/nicolasdugue/DirectedLouvain/issues/34) | **Le cache `.bin` perd le drapeau « pondéré »** (trouvé par 00) | **P0** | cpp-core | 00 | v1.0 |
| [20](issues/20-crashs-robustesse.md) | [#35](https://github.com/nicolasdugue/DirectedLouvain/issues/35) | Crashs et comportements indéfinis : `-p`, graphe vide, destructeur, CLI (trouvé par 00) | **P1** | cpp-core, cli | 00 | v1.0 |
| [01](issues/01-modularite-gamma-self-loops.md) | [#16](https://github.com/nicolasdugue/DirectedLouvain/issues/16) | Modularité : γ et self-loops (#11) | **P0** | cpp-core | 00 | v1.0 |
| [02](issues/02-seed-reproductibilite.md) | [#17](https://github.com/nicolasdugue/DirectedLouvain/issues/17) | Seed explicite et reproductibilité multi-OS | **P0** | cpp-core, cli, python | 00 | v1.0 |
| [03](issues/03-build-cmake-portable.md) | [#18](https://github.com/nicolasdugue/DirectedLouvain/issues/18) | Build CMake unifié, sans submodule SSH | **P0** | build | 00 | v1.0 |
| [04](issues/04-packaging-pypi.md) | [#19](https://github.com/nicolasdugue/DirectedLouvain/issues/19) | Paquet PyPI et wheels | **P1** | build, python | 03 | v1.1 |
| [06](issues/06-entrees-memoire-identifiants.md) | [#21](https://github.com/nicolasdugue/DirectedLouvain/issues/21) | Entrées en mémoire et identifiants arbitraires (#7, #13) | **P1** | cpp-core, python | 00, 03 | v1.1 |
| [07](issues/07-api-python-idiomatique.md) | [#22](https://github.com/nicolasdugue/DirectedLouvain/issues/22) | API Python idiomatique et `modularity(G, partition)` | **P1** | python | 01, 02, 06 | v1.1 |
| [08](issues/08-objet-hierarchie.md) | [#23](https://github.com/nicolasdugue/DirectedLouvain/issues/23) | Objet `Hierarchy` et exports tabulaires | **P1** | cpp-core, python | 07 | v1.1 |
| [12](issues/12-adaptateurs-ecosysteme-metriques.md) | [#27](https://github.com/nicolasdugue/DirectedLouvain/issues/27) | Adaptateurs NetworkX/igraph/… et `metrics` | **P1** | ecosystem | 06, 07, 08 | v1.1 |
| [11](issues/11-documentation.md) | [#26](https://github.com/nicolasdugue/DirectedLouvain/issues/26) | Site de doc, tutoriels, CITATION.cff | **P1** | docs | 03, 07 | v1.1 → v1.2 |
| [09](issues/09-cli-formats-sortie.md) | [#24](https://github.com/nicolasdugue/DirectedLouvain/issues/24) | CLI : sorties CSV et JSON, ergonomie | P2 | cli | 03, 08 | v1.2 |
| [10](issues/10-multiruns-consensus-resolution.md) | [#25](https://github.com/nicolasdugue/DirectedLouvain/issues/25) | Multi-runs, consensus (ECG), profil de γ, filtre de taille | P2 | python | 01, 02, 07, 08 | v1.2 |
| [14](issues/14-visualisation-partitions.md) | [#29](https://github.com/nicolasdugue/DirectedLouvain/issues/29) | Visualisation : graphe quotient dirigé, matrice réordonnée | P2 | viz | 08, 12 | v1.2 |
| [05](issues/05-conda-forge.md) | [#20](https://github.com/nicolasdugue/DirectedLouvain/issues/20) | conda-forge | P3 | build | 04 | v1.3 |
| [13](issues/13-backend-networkx-cdlib.md) | [#28](https://github.com/nicolasdugue/DirectedLouvain/issues/28) | Backend NetworkX et intégration cdlib | P3 | ecosystem | 04, 12 | v1.3 |
| [15](issues/15-visualisation-hierarchie-exports.md) | [#30](https://github.com/nicolasdugue/DirectedLouvain/issues/30) | Visualisation de la hiérarchie et du temps, exports Gephi | P3 | viz | 08, 10, 14 | v1.3 |
| [16](issues/16-raffinement-leiden-dirige.md) | [#31](https://github.com/nicolasdugue/DirectedLouvain/issues/31) | Raffinement Leiden dirigé | P4 | cpp-core | 00, 01, 02 | v2.0 |
| [17](issues/17-performance-grands-graphes.md) | [#32](https://github.com/nicolasdugue/DirectedLouvain/issues/32) | Performance et mémoire sur grands graphes (#2, #6) | P4 (17a : P2) | cpp-core | 00, 02, 03 | v2.0 |

**Priorités** :
- **P0** bloquant, avant toute diffusion ;
- **P1** cœur de la v1 (« installable et utilisable depuis Python ») ;
- **P2** usage avancé ;
- **P3** écosystème ;
- **P4** recherche et algorithmique.

## Dépendances

```mermaid
graph LR
  00[00 Non-régression] --> 01[01 Modularité]
  00 --> 02[02 Seed]
  00 --> 03[03 CMake]
  00 --> 18[18 Troncature poids]
  00 --> 19[19 .bin pondéré]
  00 --> 20[20 Crashs]
  18 -.->|analyse de l'issue 11| 01
  03 --> 04[04 PyPI]
  03 --> 06[06 Entrées mémoire]
  01 --> 07[07 API Python]
  02 --> 07
  06 --> 07
  07 --> 08[08 Hierarchy]
  08 --> 09[09 CLI sorties]
  08 --> 10[10 Ensembles / γ]
  07 --> 12[12 Adaptateurs]
  08 --> 12
  12 --> 14[14 Viz partitions]
  14 --> 15[15 Viz hiérarchie]
  10 --> 15
  04 --> 05[05 conda-forge]
  12 --> 13[13 Backend NX / cdlib]
  04 --> 13
  07 --> 11[11 Documentation]
  02 --> 16[16 Leiden]
  01 --> 16
  02 --> 17[17 Performance]
  03 --> 17
```

## Ordre de mise en œuvre
L'ordre prévu au départ a été ajusté en cours de route ; ci-dessous, ce qui a été fait réellement pour les premières étapes. **L'ordre de fusion des PR fait foi dans l'issue [#51](https://github.com/nicolasdugue/DirectedLouvain/issues/51).**

1. **00** seul, en premier : il fige la référence « v0 » sur `90edb0f` (#14, fusionnée).
2. **01 → 02 → 03 → 04** en une pile de PR (#36 → #37 → #38 → #39 → #40) : chaque PR part de la branche de la précédente, car elles touchent les mêmes fichiers (`community.cpp`, la CLI, le build). **20c puis 20b/e/g** (#44 → #46) viennent juste après. Les PR indépendantes (#41, #42, #43, #45) partent de la branche de 04.
3. **18** (#48) a été faite après la pile et fusionnée dans la branche de 04 ; **19** et le reste de **20** ne sont pas encore commencés.
4. **06 → 07 → 08**, avec **04** en parallèle (packaging) : release **v1.1** sur PyPI dès que 07 est mergée.
5. **12, puis 10, 14, 09** ; **11** au fil de l'eau.
6. **05, 13, 15**, puis **17a** (gain mémoire sans risque).
7. **16** et le reste de **17** : chantiers de recherche, avec note de conception d'abord.

## Correspondance avec les issues GitHub existantes
| Issue GitHub | État | Traitée par |
|---|---|---|
| #2 Coût mémoire | fermée | 17 |
| #3, #12 Usage Python | fermées | 04, 07, 11 |
| #4, #5 Comment lancer / dirigé pondéré | fermées | 09, 11 |
| #6 Échec sur 400 M nœuds | fermée | 17 |
| #7 Grands identifiants et renumérotation | fermée | 06 |
| #8, #1 Segfaults / poids | fermées | 00 (sanitizers), 18, 20 |
| #10 Décalage de niveau en Python | PR fermée | 08 |
| **#11 Self-loops et modularité** | **ouverte** | **18**, puis **01** |
| **#13 Segfault `print_level`** | **ouverte** | **20** (destructeur, bornes), 06, 08 |

## Issues GitHub
Les issues ont été créées le 2026-12-23 : roadmap NN = GitHub #(15 + NN), titres préfixés `[Roadmap NN]`, avec labels et milestones (voir le tableau ci-dessus).
**Les issues GitHub font désormais foi** : les fichiers de `issues/` sont la version initiale. Toute évolution du périmètre se discute dans l'issue GitHub.
