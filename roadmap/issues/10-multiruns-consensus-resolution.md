# 10 – Multi-runs, partition consensus, balayage de résolution, filtre de taille

| Champ | Valeur |
|---|---|
| **Priorité** | **P2 – moyenne** |
| **Type / zone** | `feature` · `python` (et `cli` pour `--n-runs`) |
| **Milestone** | v1.2 – Usage avancé et doc |
| **Dépend de** | 01, 02, 07, 08 |
| **Issue GitHub** | [#25](https://github.com/nicolasdugue/DirectedLouvain/issues/25) |
| **Branche** | `feat/10-ensembles` |

## Problème
Les usages relevés dans la littérature reproduisent tous à la main les mêmes post-traitements :
- **N runs** pour garder le meilleur Q_d, ou pour rapporter moyenne et écart-type (articles de méthode) ;
- **consensus** pour stabiliser : votre propre notebook implémente ECG (`utils.ecg`, `experiment_ecg`) au-dessus de networkit ;
- **balayage de γ** : utilisateurs en mobilité, trafic, Telegram ; leidenalg propose `resolution_profile` ;
- **filtre de taille minimale** : « communautés > 1 % des nœuds » ou « > 10 chats » dans les articles Telegram, top-k ailleurs.

## Proposition
```python
best = dl.Louvain(seed=0).fit(A, n_runs=20)                 # garde le meilleur Q_d ; res.runs_ = stats
ens  = dl.ensemble(A, n_runs=50, seed=0)                    # matrice de co-assignation (sparse)
cons = dl.consensus(A, method="ecg"|"coassoc", n_runs=64, seed=0)
prof = dl.resolution_profile(A, resolutions=np.logspace(-1, 1, 21), seed=0, n_runs=5)
# -> DataFrame : gamma, n_communities, Q_d(γ=1), Q_d^γ, taille max, NMI avec le γ précédent
part = dl.filter_small(part, min_size=10 | min_fraction=0.01, other_label=-1)
```

## Mise en œuvre prévue
1. **`n_runs`** :
   - boucle C++ libérant le GIL, seeds dérivés de façon déterministe (`seed + i` via `SeedSequence`) ;
   - parallélisme optionnel avec un pool de threads, `n_jobs` ;
   - en CLI : `--n-runs N` qui écrit le meilleur run, et la distribution de Q dans `summary.json`.
2. **ECG dirigé** : porter l'algorithme du notebook (k-core sur la version non orientée pour le poids minimum, poids d'arc = fraction de co-assignation au niveau 0), sans dépendance à networkit, en NumPy/SciPy. Variante `coassoc` : co-assignation seuillée, puis Louvain dirigé sur le graphe pondéré obtenu.
3. **`resolution_profile`** : grille fournie par l'utilisateur, ou bissection adaptative (option `adaptive=True`) qui cherche les plateaux de k.
4. **`filter_small`** : fonction pure sur la partition, réétiquetage contigu des communautés conservées.
5. Doc : un tutoriel « Évaluer la stabilité de vos communautés ».

## Tests de non-régression
- `n_runs=1, seed=s` = `fit(seed=s)` (même partition).
- `n_runs=k` : le Q_d retenu est le max des k runs individuels (recalculés séparément).
- Résultats identiques avec `n_jobs=1` et `n_jobs=4` (déterminisme du parallélisme).
- ECG : on reproduit à ±1e-6 (NMI) les résultats du notebook `run_in_python.ipynb` sur `eu-core` et `polblogs` pour un seed fixé. Le notebook sert d'oracle, gelé en golden.
- `resolution_profile` : k non décroissant en moyenne quand γ croît (test statistique sur LFR).
- `filter_small` : propriétés (couverture, tailles respectées).

## Critères d'acceptation
- [ ] Les 4 fonctions sont disponibles, documentées et testées.
- [ ] Le notebook ECG est réécrit avec l'API de la lib, sans networkit.
- [ ] Déterminisme garanti quels que soient `n_jobs` et l'OS.

## Plan de PR
Trois PR liées à des sous-issues : (10a) `n_runs` et CLI ; (10b) `ensemble`/`consensus` ; (10c) `resolution_profile` et `filter_small`.

## Hors périmètre
Raffinement Leiden (16).
