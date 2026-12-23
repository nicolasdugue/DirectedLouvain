# 16 – Option de raffinement « Leiden » pour garantir des communautés bien connectées

| Champ | Valeur |
|---|---|
| **Priorité** | **P4 – recherche** |
| **Type / zone** | `feature` · `cpp-core` |
| **Milestone** | v2.0 – Algorithmique |
| **Dépend de** | 00, 01, 02 (tests statistiques indispensables) |
| **Issue GitHub** | [#31](https://github.com/nicolasdugue/DirectedLouvain/issues/31) |
| **Branche** | `feat/16-leiden-refinement` |

## Problème
Louvain peut produire des communautés **mal connectées**, voire déconnectées (Traag *et al.* 2019). igraph 1.0 et leidenalg proposent désormais Leiden avec modularité dirigée. C'est l'argument principal pour préférer ces outils, et c'est aussi la comparaison que demanderont les relecteurs des articles qui utilisent DirectedLouvain.

## Proposition
Option `refine=True` (CLI `--refine`) qui insère, entre le déplacement local et l'agrégation, une **phase de raffinement** à la Leiden, adaptée au gain dirigé déjà implémenté :
- chaque communauté est partitionnée en sous-communautés en ne fusionnant que des nœuds bien connectés à leur sous-communauté (critère γ-connexe) ;
- l'agrégation se fait sur la partition raffinée, et la partition non raffinée sert de partition initiale du niveau suivant.

Le Louvain d'origine reste **le comportement par défaut**, pour la reproductibilité des travaux publiés.

## Mise en œuvre prévue
1. Note de conception (`docs/design/leiden-directed.md`) : adaptation du critère de connexité au cas dirigé (faible ou forte ? proposition : connexité faible pour la garantie, à discuter avec A. Perez), complexité, choix aléatoire avec θ.
2. Implémentation C++ dans `community.cpp` : nouvelle méthode `refine_partition()`, avec la partition « non raffinée » conservée dans une structure séparée.
3. File de nœuds à revisiter (*queue-based local moving*, Leiden « fast local move »), aussi activable seule (`--fast-local-move`), puisqu'elle accélère Louvain même sans raffinement.
4. Exposition dans l'API Python : `Louvain(refine=True)`.
5. Étude empirique pour la doc, et éventuellement un article : comparaison Louvain dirigé / Leiden dirigé / leidenalg / igraph sur LFR dirigé et graphes réels (Q_d, NMI, connexité, temps).

## Tests de non-régression
- **Défaut inchangé** : tous les goldens sans `--refine` sont identiques.
- Propriété garantie : avec `--refine`, toute communauté est (faiblement) connexe, vérifié sur le corpus et sur 100 graphes aléatoires (tests par propriétés avec `hypothesis`).
- Qualité : sur 50 seeds × LFR (μ ∈ {0.1…0.6}), Q_d moyen avec raffinement supérieur ou égal à celui sans raffinement moins 0,5 %, et NMI non dégradée (`-m slow`).
- Comparaison avec `leidenalg.ModularityVertexPartition` dirigé : Q_d comparable (±1 %) sur le corpus.

## Critères d'acceptation
- [ ] Note de conception validée par les deux mainteneurs avant le code.
- [ ] Garantie de connexité testée.
- [ ] Benchmarks publiés dans la doc.

## Plan de PR
- (16a) note de conception (PR docs seule, discutée) ;
- (16b) fast local move ;
- (16c) raffinement ;
- (16d) API Python et benchmarks.
