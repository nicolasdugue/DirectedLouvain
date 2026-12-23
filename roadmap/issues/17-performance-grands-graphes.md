# 17 – Performance et mémoire sur très grands graphes (> 100 M arcs)

| Champ | Valeur |
|---|---|
| **Priorité** | **P4 – recherche** (P2 pour le sous-point 17a, la réduction mémoire « facile ») |
| **Type / zone** | `performance` · `cpp-core` |
| **Milestone** | v2.0 – Algorithmique |
| **Dépend de** | 00 (benchmarks), 02 (déterminisme), 03 |
| **Issue GitHub** | [#32](https://github.com/nicolasdugue/DirectedLouvain/issues/32) — (lien avec #2, #6) |
| **Branche** | `perf/17-...` (une par sous-issue) |

## Problème
- Issue #2 : coût mémoire élevé.
- Issue #6 : un graphe d'environ 400 M nœuds échoue au deuxième niveau.
- Lecture du code :
  - le graphe est d'abord chargé en `vector<vector<pair<uint,double>>>` (`LOUT` et `LIN`) avant conversion en CSR. Cela fait un pic mémoire de plusieurs fois la taille finale ;
  - les poids `double` sont stockés même pour un graphe non pondéré dans certains chemins ;
  - les degrés cumulés sont en `unsigned long` et les voisins en `unsigned int`, avec une limite implicite à 2³² nœuds sans contrôle ;
  - `community_graph` est une copie complète du graphe ;
  - tout est mono-thread.

## Proposition
Découpage en sous-issues mesurables :
- **17a – Chargement en deux passes vers le CSR** : comptage des degrés, puis remplissage direct. Plus de `vector<vector<pair>>`. Gain attendu : pic mémoire divisé par 2 à 3.
- **17b – Types compacts** : poids `float` en option (`--float-weights`), poids absents si non pondéré, contrôle explicite des débordements d'indices avec un message clair.
- **17c – Agrégation sans copie complète** : construction du graphe agrégé directement en CSR.
- **17d – Parallélisme** OpenMP de la phase locale (stratégie par coloriage ou mises à jour asynchrones à la Grappolo / NetworKit PLM). **Mode non déterministe** explicitement signalé ; le mode séquentiel reste le défaut.
- **17e – Lecture rapide** : parseur d'entiers maison (sans `>>` iostream), lecture mmap, et option de format binaire documenté (spécification publique du `.bin`, avec numéro de version dans l'en-tête).

## Mise en œuvre prévue
Chaque sous-issue suit le même schéma :
1. Mesure **avant** (temps, pic RSS via `/usr/bin/time -v`) sur LFR 10k, 1M et un graphe réel d'au moins 100 M arcs (par exemple SNAP `twitter-2010`, ou un graphe web) ;
2. Implémentation ;
3. Mesure **après**, avec le tableau dans la PR.

## Tests de non-régression
- 17a, 17b, 17c, 17e : goldens **identiques** (partitions exactes en `-s` et `--seed`). Ces sous-issues ne doivent rien changer aux résultats. En `--float-weights`, Q_d est à 1e-5 près et la NMI supérieure à 0,99 par rapport au golden.
- 17d : pas d'égalité exacte possible. Tests statistiques : Q_d moyen sur 20 runs supérieur ou égal à celui du séquentiel moins 0,5 %, et toutes les propriétés (couverture, Q_d = oracle) respectées. Résultat déterministe avec `--threads 1`.
- Job de benchmark nightly avec historique (par exemple `github-action-benchmark`) et alerte si une régression dépasse 10 %.
- Tests de limites : graphe synthétique proche de 2³² arcs en nightly, ou à défaut test unitaire du contrôle de débordement.

## Critères d'acceptation
- [ ] 17a : pic mémoire réduit d'au moins 40 % au chargement, mesuré.
- [ ] Graphe de plus de 100 M arcs traité sur une machine de 32 Go (mesure documentée).
- [ ] Mode parallèle disponible et documenté avec ses garanties.

## Plan de PR
Une PR par sous-issue, dans l'ordre 17a → 17e → 17b → 17c → 17d.
