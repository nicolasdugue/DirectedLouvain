"""Tests de propriétés : des règles qui doivent être vraies QUELLE QUE SOIT la partition trouvée.

Pourquoi ce fichier, en plus de test_golden.py ?
------------------------------------------------
test_golden.py vérifie que le programme produit EXACTEMENT la même sortie qu'avant.
C'est très strict : dès qu'une PR change volontairement l'algorithme (nouveau générateur
aléatoire, raffinement Leiden, parallélisme...), les goldens changent et ces tests-là
ne disent plus rien.

Les tests de ce fichier, eux, vérifient des propriétés qui doivent rester vraies même
quand la partition change, par exemple :
  * chaque nœud du graphe apparaît dans la partition ;
  * la modularité affichée par le programme est la bonne (recalculée par l'oracle Python) ;
  * la modularité ne baisse jamais d'un niveau de la hiérarchie au suivant ;
  * les options -n, -r, -l et le cache .bin ne changent pas le résultat.

Rappel : format de sortie ".tree" du programme (option -l -1)
------------------------------------------------------------
La sortie est une suite de BLOCS, chacun commençant par la ligne "-1 -1" :

    -1 -1          <- bloc 0 : nœud d'origine -> communauté au niveau 0
    0 0
    1 0
    2 1
    -1 -1          <- bloc 1 : communauté du niveau 0 -> communauté au niveau 1
    0 0
    1 0

`parse_tree` (tests/tools/dlcli.py) renvoie la liste des blocs, chaque bloc étant une
liste de couples (nœud, communauté). `compose_levels` enchaîne les blocs pour obtenir,
à chaque niveau, la communauté de chaque NŒUD D'ORIGINE : un dict {label: communauté}.

Les fonctions utilisées ici :
  * read_edgelist(fichier)              -> (src, dst, poids), tableaux numpy (tools/oracle.py)
  * directed_modularity(src, dst, poids, partition, gamma) -> Q_d calculée en Python, sans le C++
  * run_community(graphe, options, dossier) -> lance le binaire sur une copie du graphe (tools/dlcli.py)
  * load_golden(id)                     -> (résumé JSON, stdout de référence) d'un cas de tests/cases.json
"""
import subprocess

import pytest
from sklearn.metrics import normalized_mutual_info_score

from conftest import CASES, CASES_BY_ID, load_golden
from dlcli import (DATA_DIR, community_binary, compose_levels, parse_partition, parse_stderr, parse_tree,
                   run_community)
from oracle import directed_modularity, nodes_of, read_edgelist

# Cas de tests/cases.json dont la sortie est un arbre (.tree) et qui ne plantent pas.
TREE_CASES = [c for c in CASES if c.get("expect", "ok") == "ok" and c["output"] == "tree"]

# Le programme affiche Q avec 6 décimales ("modularity: 0.829874") : on ne peut pas
# exiger une égalité plus précise que 1e-6 avec la valeur exacte de l'oracle.
REPORTED_DIGITS_TOL = 1e-6

# Bugs connus sur master@90edb0f, figés en "xfail strict" : le test est censé échouer
# aujourd'hui. Quand le bug sera corrigé, il passera, pytest signalera "XPASS" comme une
# erreur, et la PR de correction devra retirer l'entrée (cf. roadmap/issues/18).
# (issue11_selfloops en est sorti avec la roadmap issue 18 : poids tronqués en entiers.)
VERBOSE_DRIFT_KNOWN_BUG = {}


# =============================================================================
# Petits utilitaires
# =============================================================================

def gamma_of(options):
    """Valeur de la résolution passée avec -g (1.0 si l'option est absente)."""
    return float(options[options.index("-g") + 1]) if "-g" in options else 1.0


def displays_full_tree(case):
    """Vrai si le cas affiche toute la hiérarchie (-l -1), faux s'il n'affiche qu'un niveau (-l k)."""
    options = case["options"]
    return options[options.index("-l") + 1] == "-1"


def as_groups(partition):
    """Transforme {nœud: communauté} en liste triée de groupes de nœuds.

    Sert à comparer deux partitions sans tenir compte des NUMÉROS de communautés :
    {0: 0, 1: 0, 2: 1} et {0: 5, 1: 5, 2: 3} donnent toutes deux [[0, 1], [2]].
    """
    groups = {}
    for node, community in partition.items():
        groups.setdefault(community, set()).add(node)
    return sorted(sorted(group) for group in groups.values())


@pytest.fixture(scope="module")
def golden_runs():
    """Sorties de référence (goldens) déjà découpées en blocs, pour chaque cas "tree".

    Renvoie {id_du_cas: (cas, résumé_json, blocs)}. Ces tests lisent les fichiers
    de tests/golden/ et ne relancent pas le binaire : c'est test_golden.py qui garantit
    que le binaire actuel produit toujours exactement ces sorties.
    """
    runs = {}
    for case in TREE_CASES:
        summary, stdout = load_golden(case["id"])
        runs[case["id"]] = (case, summary, parse_tree(stdout))
    return runs


# =============================================================================
# 1. Propriétés vérifiées sur chaque cas du corpus
#    (la classe est paramétrée : chaque méthode tourne une fois par cas "tree")
# =============================================================================

@pytest.mark.parametrize("case_id", [c["id"] for c in TREE_CASES])
class TestTreeStructure:

    def test_blocks_are_consistent(self, golden_runs, case_id):
        """La sortie .tree est bien formée.

        - Le bloc 0 contient chaque nœud du graphe exactement une fois.
        - Dans chaque bloc, les communautés sont numérotées 0, 1, ..., k-1 sans trou.
        - Le bloc k décrit exactement les communautés du bloc k-1 (une ligne par communauté).
        """
        case, _, blocks = golden_runs[case_id]
        src, dst, _ = read_edgelist(DATA_DIR / case["graph"])
        full_tree = displays_full_tree(case)

        if full_tree:
            assert {node for node, _ in blocks[0]} == nodes_of(src, dst), "le niveau 0 doit couvrir tous les nœuds"
            assert len(blocks[0]) == len(nodes_of(src, dst)), "chaque nœud doit apparaître une seule fois"

        for k, block in enumerate(blocks):
            communities = sorted({community for _, community in block})
            assert communities == list(range(len(communities))), f"bloc {k} : communautés non numérotées 0..k-1"
            if full_tree and k > 0:
                previous_communities = {community for _, community in blocks[k - 1]}
                assert sorted(node for node, _ in block) == sorted(previous_communities), \
                    f"le bloc {k} doit avoir une ligne par communauté du bloc {k - 1}"

    def test_reported_modularity_matches_oracle(self, golden_runs, case_id):
        """La ligne "modularity: X" de stderr est la modularité dirigée STANDARD (gamma = 1)
        de la partition finale, quelle que soit l'option -g.

        C'est la valeur à citer dans un article : elle ne dépend pas du paramètre de résolution.
        On la recalcule avec l'oracle Python (gamma = 1) sur la partition affichée.
        """
        case, summary, blocks = golden_runs[case_id]
        if not displays_full_tree(case):
            pytest.skip("sortie partielle (-l k) : la partition finale n'est pas affichée")
        src, dst, weights = read_edgelist(DATA_DIR / case["graph"])
        final_partition = compose_levels(blocks)[-1]
        expected = directed_modularity(src, dst, weights, final_partition, gamma=1.0)
        assert summary["stderr"]["modularity"] == pytest.approx(expected, abs=REPORTED_DIGITS_TOL)

    def test_reported_quality_matches_oracle(self, golden_runs, case_id):
        """La ligne "quality (gamma=g): X" de stderr est la fonction réellement optimisée,
        Q_d^gamma, de la partition finale (roadmap issue 01).

        Avant la correction, cette ligne n'existait pas et la valeur affichée ignorait gamma.
        """
        case, summary, blocks = golden_runs[case_id]
        if not displays_full_tree(case):
            pytest.skip("sortie partielle (-l k)")
        gamma = gamma_of(case["options"])
        src, dst, weights = read_edgelist(DATA_DIR / case["graph"])
        final_partition = compose_levels(blocks)[-1]
        assert summary["stderr"].get("quality_gamma") == gamma
        expected = directed_modularity(src, dst, weights, final_partition, gamma)
        assert summary["stderr"].get("quality") == pytest.approx(expected, abs=REPORTED_DIGITS_TOL)

    def test_quality_never_decreases_across_levels(self, golden_runs, case_id):
        """D'un niveau de la hiérarchie au suivant, la fonction optimisée ne baisse jamais.

        Louvain ne fusionne des communautés que si cela augmente Q_d^gamma : la valeur au
        niveau k+1 doit donc être >= à celle du niveau k (à 1e-9 près, arrondis flottants).
        On vérifie aussi que chaque valeur reste dans [-1, 1].
        """
        case, _, blocks = golden_runs[case_id]
        if not displays_full_tree(case):
            pytest.skip("sortie partielle (-l k)")
        src, dst, weights = read_edgelist(DATA_DIR / case["graph"])
        gamma = gamma_of(case["options"])
        per_level = [directed_modularity(src, dst, weights, partition, gamma) for partition in compose_levels(blocks)]
        assert all(-1.0 <= q <= 1.0 for q in per_level)
        assert all(after >= before - 1e-9 for before, after in zip(per_level, per_level[1:])), per_level

    def test_verbose_modularity_matches_oracle(self, golden_runs, case_id, request):
        """En mode -v, chaque ligne "... increased from X to Y" donne la vraie valeur du niveau.

        Y est la fonction optimisée, Q_d^gamma (Q_d standard si gamma = 1), de la partition
        obtenue à ce niveau. Le programme calcule Y en ajoutant les gains successifs à X :
        s'il y a une erreur dans les gains, ou si X et les gains ne mesurent pas la même chose
        (cas de gamma != 1 avant la roadmap issue 01), Y s'écarte de la vraie valeur.
        """
        if case_id in VERBOSE_DRIFT_KNOWN_BUG:
            request.node.add_marker(pytest.mark.xfail(strict=True, reason=VERBOSE_DRIFT_KNOWN_BUG[case_id]))
        case, summary, blocks = golden_runs[case_id]
        verbose_levels = summary["stderr"]["verbose_levels"]
        if not verbose_levels:
            pytest.skip("nécessite -v")
        gamma = gamma_of(case["options"])
        src, dst, weights = read_edgelist(DATA_DIR / case["graph"])
        for level, partition in zip(verbose_levels, compose_levels(blocks)):
            expected = directed_modularity(src, dst, weights, partition, gamma)
            assert level["modularity_after"] == pytest.approx(expected, abs=REPORTED_DIGITS_TOL), \
                f"niveau {level['level']}"

    def test_aggregation_preserves_quality(self, golden_runs, case_id, request):
        """Agréger le graphe (une communauté devient un nœud) ne change pas la valeur de la partition.

        En mode -v : la valeur de départ du niveau k+1 (X, calculée sur le graphe agrégé)
        doit égaler la valeur d'arrivée du niveau k (Y). Ce test est très sensible au
        traitement des self-loops, puisque les arcs internes deviennent des self-loops.
        """
        if case_id in VERBOSE_DRIFT_KNOWN_BUG:
            request.node.add_marker(pytest.mark.xfail(strict=True, reason=VERBOSE_DRIFT_KNOWN_BUG[case_id]))
        _, summary, _ = golden_runs[case_id]
        verbose_levels = summary["stderr"]["verbose_levels"]
        if len(verbose_levels) < 2:
            pytest.skip("nécessite -v et au moins deux niveaux")
        for previous, current in zip(verbose_levels, verbose_levels[1:]):
            assert current["modularity_before"] == pytest.approx(previous["modularity_after"], abs=REPORTED_DIGITS_TOL), \
                f"niveau {previous['level']} -> {current['level']}"


# =============================================================================
# 2. Les options du programme sont cohérentes entre elles
# =============================================================================

def test_last_level_option_matches_tree(golden_runs):
    """-l -2 (dernier niveau seul) donne les mêmes groupes que le dernier niveau de -l -1."""
    _, last_level_stdout = load_golden("example_graph_lastlevel")
    _, _, blocks = golden_runs["example_graph"]
    assert as_groups(parse_partition(last_level_stdout)) == as_groups(compose_levels(blocks)[-1])


def test_level_option_matches_tree(golden_runs):
    """-l 1 affiche exactement le premier bloc de la sortie complète -l -1."""
    _, _, level1_blocks = golden_runs["example_graph_level1"]
    _, _, all_blocks = golden_runs["example_graph"]
    assert level1_blocks == [all_blocks[0]]


def test_renumbered_option_gives_same_grouping(golden_runs):
    """-n (« graphe déjà numéroté de 0 à n-1 ») donne les mêmes groupes à chaque niveau.

    Les numéros de communautés peuvent différer (l'ordre interne des nœuds change),
    d'où la comparaison avec as_groups.
    """
    _, _, without_n = golden_runs["karate_weighted"]
    _, _, with_n = golden_runs["karate_weighted_option_n"]
    assert [as_groups(p) for p in compose_levels(without_n)] == [as_groups(p) for p in compose_levels(with_n)]


@pytest.mark.parametrize("case_id", [
    "big_ids",
    "eu_core",
    pytest.param("karate_weighted", marks=pytest.mark.xfail(
        reason="KNOWN BUG: the .bin format does not store whether the graph is weighted "
               "(TODO in Graph::load): a weighted graph reloaded from .bin is treated as unweighted")),
])
def test_binary_cache_roundtrip(case_id, workdir):
    """Relancer le programme sur le fichier .bin qu'il a créé donne exactement la même sortie.

    Chaque exécution sur un edgelist écrit <nom>.bin à côté, et le README conseille de le
    réutiliser. Étapes : 1) lancement sur l'edgelist (doit donner le golden),
    2) lancement sur le .bin produit (doit donner le même golden).
    """
    case = CASES_BY_ID[case_id]
    _, golden_stdout = load_golden(case_id)

    first = run_community(case["graph"], case["options"], workdir)
    assert first.stdout == golden_stdout
    bin_file = workdir / (case["graph"][:-4] + ".bin")   # "eu_core.txt" -> "eu_core.bin"
    assert bin_file.exists()

    second = subprocess.run([str(community_binary()), "-f", bin_file.name] + case["options"], cwd=workdir,
                            capture_output=True, text=True)
    assert second.returncode == 0, second.stderr
    assert second.stdout == golden_stdout


@pytest.mark.parametrize("case_id", ["big_ids", "karate_weighted"])
def test_reproducibility_option_does_not_change_results(case_id, workdir):
    """-r (écrire le graphe renuméroté sur disque) ne doit rien changer au résultat."""
    case = CASES_BY_ID[case_id]
    _, golden_stdout = load_golden(case_id)
    result = run_community(case["graph"], case["options"] + ["-r"], workdir)
    assert result.returncode == 0, result.stderr
    assert result.stdout == golden_stdout


WEIGHTED_GRAPHS = ["example_graph.txt", "karate_weighted.txt", "issue11_selfloops_weighted.txt",
                   "fractional_weights.txt"]


@pytest.mark.parametrize("factor", [0.1, 10, 3.7])
@pytest.mark.parametrize("graph", WEIGHTED_GRAPHS)
def test_weight_scaling_does_not_change_results(graph, factor, tmp_path):
    """Multiplier tous les poids par une constante ne change pas la modularité : les groupes
    trouvés à chaque niveau et la Q affichée doivent donc rester les mêmes (roadmap issue 18 :
    les poids étaient tronqués en entiers, et le résultat dépendait de leur échelle)."""
    lines = (DATA_DIR / graph).read_text().splitlines()
    scaled = "".join(f"{u} {v} {float(w) * factor!r}\n" for u, v, w in (line.split() for line in lines))
    (tmp_path / "scaled.txt").write_text(scaled)
    reference = run_community(graph, ["-s", "-l", "-1"], tmp_path / "reference")
    result = subprocess.run([str(community_binary()), "-f", "scaled.txt", "-s", "-l", "-1"], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert [as_groups(p) for p in compose_levels(parse_tree(result.stdout))] == \
        [as_groups(p) for p in compose_levels(parse_tree(reference.stdout))]
    assert parse_stderr(result.stderr).modularity == pytest.approx(parse_stderr(reference.stderr).modularity,
                                                                   abs=REPORTED_DIGITS_TOL)


# =============================================================================
# 3. Mode aléatoire (sans -s)
#    Le résultat change à chaque exécution : pas de golden possible, on ne vérifie
#    que des propriétés, sur plusieurs exécutions.
# =============================================================================

@pytest.mark.parametrize("graph", ["karate_weighted.txt", "eu_core.txt", "sbm_planted_300.txt"])
def test_random_mode_invariants(graph, tmp_path):
    """Sur 5 exécutions aléatoires : tous les nœuds sont couverts, Q affichée = Q de l'oracle,
    et Q > 0.2 (ces trois graphes ont une structure en communautés nette)."""
    src, dst, weights = read_edgelist(DATA_DIR / graph)
    for run in range(5):
        result = run_community(graph, ["-l", "-1"], tmp_path / str(run))
        assert result.returncode == 0, result.stderr
        final_partition = compose_levels(parse_tree(result.stdout))[-1]
        assert set(final_partition) == nodes_of(src, dst)
        q = directed_modularity(src, dst, weights, final_partition)
        assert parse_stderr(result.stderr).modularity == pytest.approx(q, abs=REPORTED_DIGITS_TOL)
        assert q > 0.2


def test_planted_partition_is_recovered(tmp_path):
    """Sur un graphe généré avec 5 communautés connues (sbm_planted_300), l'algorithme
    les retrouve : NMI > 0.9 avec la vérité terrain, sur 5 exécutions aléatoires.

    La NMI (information mutuelle normalisée) vaut 1 si les deux partitions sont
    identiques (aux numéros près) et ~0 si elles n'ont rien à voir.
    """
    truth = {}
    for line in (DATA_DIR / "sbm_planted_300.gt").read_text().splitlines():
        node, community = map(int, line.split())
        truth[node] = community
    nodes = sorted(truth)
    for run in range(5):
        result = run_community("sbm_planted_300.txt", ["-l", "-1"], tmp_path / str(run))
        found = compose_levels(parse_tree(result.stdout))[-1]
        nmi = normalized_mutual_info_score([truth[u] for u in nodes], [found[u] for u in nodes])
        assert nmi > 0.9, f"exécution {run} : NMI = {nmi:.3f}"


@pytest.mark.slow
def test_random_mode_quality_distribution(tmp_path):
    """(Lent, lancé la nuit avec `pytest -m slow`.) Sur 30 exécutions aléatoires de eu_core,
    la Q moyenne ne doit pas être nettement pire que celle du mode déterministe (golden).

    Sert à détecter une perte de qualité lors des évolutions algorithmiques (issues 16, 17).
    """
    src, dst, weights = read_edgelist(DATA_DIR / "eu_core.txt")
    qualities = []
    for run in range(30):
        result = run_community("eu_core.txt", ["-l", "-1"], tmp_path / str(run))
        qualities.append(directed_modularity(src, dst, weights, compose_levels(parse_tree(result.stdout))[-1]))
    mean_q = sum(qualities) / len(qualities)
    deterministic_q = load_golden("eu_core")[0]["tree"]["oracle_modularity_per_level"][-1]
    assert mean_q > deterministic_q - 0.02, (mean_q, deterministic_q)


# =============================================================================
# 4. Hygiène du corpus
# =============================================================================

def test_no_side_files_in_corpus():
    """Le programme écrit des fichiers à côté de son entrée (.bin, *_renum*). Les tests le
    lancent toujours sur des copies : tests/data/ ne doit jamais contenir ces fichiers."""
    generated = [p.name for p in DATA_DIR.iterdir() if p.suffix == ".bin" or "renum" in p.name]
    assert not generated, generated
