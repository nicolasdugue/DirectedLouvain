# 06 – Entrées en mémoire (NumPy, SciPy, listes) et identifiants de nœuds arbitraires

| Champ | Valeur |
|---|---|
| **Priorité** | **P1 – haute** |
| **Type / zone** | `feature` · `cpp-core`, `python` |
| **Milestone** | v1.1 – Python installable |
| **Dépend de** | 00, 03 |
| **Bloque** | 07, 12 |
| **Issue GitHub** | [#21](https://github.com/nicolasdugue/DirectedLouvain/issues/21) — (lien avec #7) |
| **Branche** | `feat/06-in-memory-input` |

## Problème
- Le module Python n'accepte **qu'un chemin de fichier**. Pour passer d'un graphe NetworkX ou igraph à DirectedLouvain, il faut écrire un fichier `.edge` sur disque puis relire un `.tree`. C'est exactement ce que fait `python-binding/notebook/utils.py` avec `subprocess`.
- Les constructeurs `Graph(vector<vector<...>>)` ajoutés récemment (commits `be6956e`, `c942be6`, `69a389b`) ne sont pas exposés en Python.
- Les identifiants doivent être des entiers ; les grands identifiants non contigus posent problème (issue GitHub #7 : des ID à 8 chiffres donnaient environ 40 M nœuds au lieu de 300 k).
- Les étiquettes textuelles (noms de pays, de gènes, de comptes) sont la norme dans les usages relevés (commerce, gènes, Telegram) et ne sont pas prises en charge.

## Proposition
1. **C++** : un constructeur CSR direct
   `Graph(size_t n, const vector<uint32_t>& src, const vector<uint32_t>& dst, const vector<double>* w)`,
   qui construit le CSR sans passer par `vector<vector<pair>>`, donc avec moins de mémoire.
2. **Python, entrées acceptées** par une fonction interne `_to_core_graph(obj, weight=...)` :
   - tableau NumPy `(m, 2)` ou `(m, 3)`, ou trois tableaux `src, dst, w` ;
   - `scipy.sparse` (CSR/CSC/COO) : on passe **directement les tableaux CSR**, puisque c'est le format interne. Copie minimale, transposition pour les arcs entrants ;
   - liste d'adjacence Python (constructeurs existants) ;
   - `pandas.DataFrame` avec colonnes `source`, `target`, `weight` configurables ;
   - chemin de fichier (comportement actuel conservé).
3. **Identifiants arbitraires** : côté Python, un `pandas.factorize` ou `np.unique(return_inverse=True)` transforme n'importe quels labels hachables en 0..n-1. La table inverse est conservée et les résultats sont **toujours** rendus dans les labels d'origine.

## Mise en œuvre prévue
1. Constructeur CSR en C++, avec ses tests unitaires (degrés, poids, self-loops, équivalence avec le constructeur fichier).
2. Binding pybind11 avec `py::array_t<uint32_t, c_style | forcecast>` pour éviter les copies inutiles, et libération du GIL (`py::gil_scoped_release`) pendant `run()`.
3. Module `directedlouvain/_input.py` : détection du type d'entrée et normalisation.
4. Validation des entrées avec des messages d'erreur clairs : poids négatifs, NaN, tailles incohérentes, graphe vide.
5. **Bornes et robustesse** : `print_level`/`get_level` hors bornes lèvent une `IndexError` au lieu d'un segfault. C'est la correction de l'issue GitHub #13, avec un test qui la reproduit.

## Tests de non-régression
- **Équivalence d'entrées** : pour chaque graphe du corpus, partitions et Q identiques (mode `-s` et `--seed`) que l'entrée soit un fichier, NumPy, SciPy, une liste ou un DataFrame. C'est le test central de l'issue.
- Labels textuels : en permutant ou renommant les labels, on obtient la même partition à renommage près (NMI = 1).
- Grands ID (graphe de #7) : `n` = nombre réel de nœuds.
- #13 : `get_level(k)` pour k ≥ nombre de niveaux lève `IndexError`.
- Mémoire : sur le LFR de 1 M d'arcs, le pic mémoire en entrée SciPy est inférieur ou égal à celui de l'entrée fichier.

## Critères d'acceptation
- [ ] Les 5 types d'entrée sont pris en charge, testés et documentés.
- [ ] Plus aucun segfault sur un niveau hors bornes.
- [ ] Les labels d'origine sont rendus quel que soit le type d'entrée.

## Plan de PR
- (a) Constructeur CSR C++ et tests ;
- (b) binding NumPy/SciPy, labels et correction #13.

## Hors périmètre
Objets NetworkX et igraph (12). API haut niveau (07).
