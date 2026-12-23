# Corpus de test (figé)

Ne jamais modifier un fichier existant : cela invaliderait les goldens (chaque golden stocke le SHA-256 de son graphe). Pour un nouveau cas, on ajoute un fichier et une entrée dans `tests/cases.json`.

| Fichier | Nœuds / arcs | Pondéré | Pourquoi |
|---|---|---|---|
| `example_graph.txt` | 18 291 / 23 821 | oui (entiers) | copie de `examples/graph.txt`, cas « réaliste » historique du README |
| `karate_weighted.txt` | 34 / 78 | oui | copie de `examples/zachary-karate-club.txt` (Zachary 1977, pondéré) |
| `karate_halves.part` | 34 | — | partition initiale pour `-p` (nœuds < 17 dans 0, les autres dans 1) |
| `eu_core.txt` | 986 / 16 064 | non | email-Eu-core (SNAP, Leskovec et al.), version du notebook |
| `polblogs.txt` | 1 222 / 16 714 | non | blogs politiques (Adamic & Glance 2005), version du notebook (self-loops retirés) |
| `sbm_planted_300.txt` + `.gt` | 300 / 2 725 | non | partition plantée dirigée à 5 blocs, `gen_sbm.py --nodes 300 --blocks 5 --seed 42` ; `.gt` = vérité terrain |
| `issue11_selfloops_weighted.txt` | 4 / 10 | oui (2.5 : non entier) | graphe de l'issue GitHub #11, avec self-loops |
| `fractional_weights.txt` | 6 / 8 | oui (< 1) | deux triangles à poids fractionnaires : révèle la troncature des poids |
| `big_ids.txt` | 6 / 7 | non | identifiants à 8 chiffres non contigus (issue GitHub #7) |
| `sinks_sources.txt` | 7 / 8 | non | source pure (6) ; Q calculable à la main (0.375) |
| `two_triangles_one_way.txt` | 6 / 13 | non | deux triangles réciproques reliés par un arc ; Q = 72/169 |
| `single_node_selfloop.txt` | 1 / 1 | non | cas dégénéré |
| `empty.txt` | 0 / 0 | — | cas dégénéré : erreur explicite « contains no arc » (`test_cli.py`) |

Les graphes « métier » de plus grande taille (benchmarks) ne sont pas versionnés : ils sont générés à la volée par `tests/tools/gen_sbm.py`.
