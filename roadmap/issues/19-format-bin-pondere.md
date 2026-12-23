# 19 – Le cache binaire `.bin` perd l'information « pondéré »

| Champ | Valeur |
|---|---|
| **Priorité** | **P0 – bloquant** (résultats silencieusement faux) |
| **Type / zone** | `bug` · `cpp-core`, `cli` |
| **Milestone** | v1.0 – Fondations |
| **Dépend de** | 00 |
| **Issue GitHub** | [#34](https://github.com/nicolasdugue/DirectedLouvain/issues/34) |
| **Branche** | `fix/19-bin-weighted` |

## Problème
Chaque exécution sur un edgelist écrit `<nom>.bin` à côté de l'entrée, et le README recommande de réutiliser ce fichier. Or `Graph::write` n'écrit les poids que si le graphe est pondéré, **sans enregistrer ce drapeau**. `Graph::load` ne peut donc pas savoir s'il doit les relire : il traite le graphe comme non pondéré (`TODO` dans [src/graph.cpp](../../src/graph.cpp), `Graph::load`).

Mis en évidence par les tests : karate pondéré relu depuis `.bin` donne un poids total de 78 au lieu de 231 et une partition différente. Sur `example_graph`, la sortie relue depuis `.bin` compte des dizaines de millions de lignes : les poids écrits sont interprétés comme des degrés et des voisins.

Autres défauts du format : pas d'en-tête, pas de version, pas de contrôle de taille, tailles de types dépendantes de la plateforme (`unsigned long` = 4 octets sous Windows, 8 sous Linux).

## Mise en œuvre prévue
1. Nouveau format versionné : en-tête `magic "DLBN"`, `uint32 version`, `uint8 weighted`, `uint64 nodes`, `uint64 arcs`, puis les tableaux avec des types à **taille fixe** (`uint64_t` pour les degrés cumulés, `uint32_t` pour les voisins, `double` pour les poids), en little-endian explicite.
2. `load` vérifie magic, version et taille du fichier. Erreur claire si le fichier est incohérent ou tronqué.
3. **Ancien format** (sans en-tête) : détecté ; lu avec un avertissement s'il est cohérent en non pondéré, refusé sinon, avec le message « régénérez le .bin à partir de l'edgelist ».
4. Spécification du format dans la doc (prépare l'issue 17e).
5. Retirer les `xfail` de `test_binary_cache_roundtrip[karate_weighted]` et le `[!shouldfail]` du test C++.

## Tests de non-régression
- Aller-retour edgelist → `.bin` → résultat identique, pour **tous** les cas du corpus (pondérés compris).
- Fichier `.bin` tronqué ou corrompu : erreur propre (code 1), pas de crash.
- Tous les goldens edgelist **inchangés**.

## Critères d'acceptation
- [ ] Aller-retour exact pour les graphes pondérés.
- [ ] Format versionné et documenté.
- [ ] Les anciens `.bin` sont soit lus correctement, soit refusés explicitement.
