# 18 – Les poids sont tronqués en entiers pendant l'optimisation

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** (résultats faux sur tout graphe à poids non entiers) |
| **Type / zone** | `bug` · `cpp-core` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00 (trouvé par le harnais) |
| **Bloque** | 01 (l'analyse de l'issue GitHub #11 en dépend : son graphe a des poids 2.5) |
| **Issue GitHub** | [#33](https://github.com/nicolasdugue/DirectedLouvain/issues/33) |
| **Branche** | `fix/18-weight-truncation` |

## Problème
`Graph::get_weighted_out_neighbor` et `Graph::get_weighted_in_neighbor` ([include/graph.hpp:180-188](../../include/graph.hpp)) renvoient `unsigned int` alors que les poids sont stockés en `double`. Ils servent dans `list_neighboring_communities` pour le poids des liens vers chaque communauté voisine, donc dans le **gain de modularité**.

Conséquences, mises en évidence par les tests :
- **poids < 1** : tronqués à 0, aucun gain positif, l'algorithme ne fusionne rien (`fractional_weights` : Q = −0,166 au lieu d'au moins 0,4 pour la partition évidente) ;
- **poids non entiers > 1** (2.5 → 2) : les gains sont faux, et la valeur « modularity increased to » affichée en verbose dérive de la vraie Q (issue11 : 0,1167 affiché au lieu de 0,1453) ;
- **le résultat dépend d'un facteur d'échelle** des poids, alors que la modularité y est invariante.

Les degrés pondérés, eux, sont corrects (`double`). C'est ce qui explique que la Q finale rapportée reste égale à l'oracle, alors que la partition est sous-optimale.

**Impact sur les usages** : flux normalisés, probabilités, corrélations, matrices de transition… Une partie des usages relevés dans la littérature (commerce en parts, réseaux de causalité financiers) a des poids fractionnaires.

## Mise en œuvre prévue
1. Retirer le marqueur `[!shouldfail]` du test C++ et les `xfail` de `test_known_bugs.py` et de `test_properties.py` (issue11). Ils deviennent des tests normaux.
2. Corriger le type de retour (`double`) des deux accesseurs. Vérifier aussi les littéraux `1.f` (float) du même fichier et les accumulateurs.
3. Audit des autres conversions implicites `double` → entier : compiler avec `-Wconversion -Wfloat-conversion` et traiter chaque avertissement pertinent.
4. Ajouter un test de propriété : invariance par changement d'échelle des poids (×0,1, ×10, ×3,7) sur tout le corpus pondéré.

## Tests de non-régression
- Goldens à **poids entiers** (`example_graph*`, `karate_weighted*`) et non pondérés : **inchangés**. C'est l'attendu et la preuve que la correction est ciblée.
- Goldens à poids non entiers (`issue11_selfloops`, `fractional_weights`) : modifiés, avec ΔQ et NMI dans la PR.

## Critères d'acceptation
- [ ] `fractional_weights` trouve les deux triangles.
- [ ] Invariance par changement d'échelle testée.
- [ ] Note dans le CHANGELOG : les résultats publiés sur des graphes à poids non entiers peuvent changer.

## Plan de PR
Commit 1 : tests rendus normaux (rouges). Commit 2 : correction. Commit 3 : goldens régénérés.
