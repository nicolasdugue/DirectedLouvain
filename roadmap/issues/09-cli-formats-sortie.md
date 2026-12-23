# 09 – CLI : formats de sortie standard (CSV, TSV, JSON) et ergonomie

| Champ | Valeur |
|---|---|
| **Priorité** | **P2 – moyenne** |
| **Type / zone** | `feature` · `cli` |
| **Milestone** | v1.2 – Usage avancé et doc |
| **Dépend de** | 03, 08 (même sémantique de niveaux) |
| **Issue GitHub** | [#24](https://github.com/nicolasdugue/DirectedLouvain/issues/24) — (lien avec #4, #5) |
| **Branche** | `feat/09-cli-output` |

## Problème
- La sortie est un format `.tree` propriétaire : blocs séparés par une ligne `-1 -1`, à reparser avec le binaire `hierarchy`.
- Q_d et les temps de calcul sont mélangés aux logs sur `stderr`.
- Des fichiers sont écrits implicitement à côté de l'entrée : `.bin` systématique, fichiers `_renum` avec `-r`.
- Les issues GitHub #4 et #5 montrent la confusion sur la façon de lancer un calcul dirigé et pondéré.

Les utilisateurs non informaticiens (économie, transport, santé) enchaînent avec R, Excel ou QGIS : ils ont besoin de CSV.

## Proposition
```
community -f graph.txt --output-format csv --output out/ [--level all|-1|k]
  -> out/partition.csv     (node,level_0,level_1,...)
  -> out/summary.json      (version, options, seed, n, m, weighted, levels, modularity_per_level, sizes, temps)
community -f graph.txt --output-format tree      # comportement actuel (défaut pendant une version)
```

## Mise en œuvre prévue
1. Abstraction `Writer` en C++ (`TreeWriter`, `CsvWriter`, `JsonWriter`), choisie par `--output-format`. JSON écrit à la main ou avec nlohmann/json (header-only, licence MIT).
2. `--output <dir|file>` ; sans cette option, sortie sur stdout comme aujourd'hui.
3. `--no-cache` pour ne pas écrire le `.bin`. Le cache est **désactivé par défaut** au bout de deux versions, avec un avertissement de dépréciation entre-temps.
4. `-h` réécrit avec un exemple par cas fréquent : non pondéré, pondéré, γ, seed, partition initiale. La détection automatique du poids (3ᵉ colonne) est rappelée clairement.
5. Option `--delimiter` pour les fichiers d'entrée CSV (virgule, tabulation).
6. Le binaire `hierarchy` reste en place, avec un `--format csv`.

## Tests de non-régression
- `--output-format tree` : sortie **octet pour octet identique** aux goldens `.tree` actuels (format historique gelé).
- CSV et JSON : contenu équivalent aux goldens (parsing dans pytest), et validation du JSON par un schéma (`tests/schema/summary.schema.json`).
- Pas de `.bin` écrit avec `--no-cache` (le test vérifie le répertoire).
- Entrée CSV avec virgules = entrée espacée.

## Critères d'acceptation
- [ ] Sorties CSV et JSON documentées, avec un schéma JSON versionné.
- [ ] Format `.tree` inchangé par défaut.
- [ ] Aide CLI avec exemples.

## Plan de PR
- (a) writers et `--output-format` ;
- (b) `--no-cache`, `--delimiter` et aide.

## Hors périmètre
Formats graphe (GEXF/GraphML) : issue 15.
