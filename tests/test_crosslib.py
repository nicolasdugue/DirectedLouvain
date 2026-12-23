"""Toutes les implémentations de référence calculent la même modularité dirigée (roadmap issue 01).

Pour chaque graphe du corpus, on prend la partition de référence de DirectedLouvain (golden,
mode déterministe) et on vérifie que l'oracle Python, NetworkX, scikit-network, igraph et
leidenalg donnent la même valeur de Q_d^gamma, pour gamma = 0.5, 1 et 2. On vérifie aussi
que la valeur affichée par DirectedLouvain (6 décimales) est la bonne.

Les librairies absentes sont ignorées (pytest.importorskip). Le rapport complet, qui compare
aussi les partitions TROUVÉES par chaque librairie, est produit par
tests/tools/compare_libraries.py.

Pièges rencontrés (documentés ici pour ne pas y retomber) :
  * leidenalg : la propriété `.modularity` ignore les poids ; `quality()` donne Q_d ;
  * igraph 1.0 : `Graph.modularity(..., directed=True)` est correct, mais
    `community_leiden(objective_function="modularity")` n'optimise pas la modularité dirigée.
"""
from collections import defaultdict

import pytest

from conftest import CASES_BY_ID, load_golden
from dlcli import DATA_DIR, compose_levels, parse_tree
from oracle import directed_modularity, read_edgelist

CASES = ["karate_weighted", "two_triangles_one_way", "sinks_sources", "issue11_selfloops", "fractional_weights",
         "big_ids", "sbm_planted_300", "eu_core", "polblogs", "example_graph"]
GAMMAS = [0.5, 1.0, 2.0]
TOL = 1e-10


def reference(case_id):
    """(index, merged arcs, partition indexed 0..n-1, oracle arrays, reported Q) for a golden case."""
    case = CASES_BY_ID[case_id]
    summary, stdout = load_golden(case_id)
    src, dst, w = read_edgelist(DATA_DIR / case["graph"])
    labels = sorted(set(src.tolist()) | set(dst.tolist()))
    index = {u: i for i, u in enumerate(labels)}
    merged = defaultdict(float)  # multi-arcs merged: equivalent for modularity
    for u, v, x in zip(src.tolist(), dst.tolist(), w.tolist()):
        merged[(index[u], index[v])] += x
    final = compose_levels(parse_tree(stdout))[-1]
    partition = [final[u] for u in labels]
    return index, sorted(merged.items()), partition, (src, dst, w, final), summary["stderr"]["modularity"]


@pytest.fixture(scope="module", params=CASES)
def ref(request):
    return reference(request.param)


def oracle_value(ref, gamma):
    _, _, _, (src, dst, w, final), _ = ref
    return directed_modularity(src, dst, w, final, gamma)


def test_reported_value(ref):
    assert ref[4] == pytest.approx(oracle_value(ref, 1.0), abs=1e-6)


@pytest.mark.parametrize("gamma", GAMMAS)
def test_networkx(ref, gamma):
    nx = pytest.importorskip("networkx")
    index, arcs, partition, _, _ = ref
    g = nx.DiGraph()
    g.add_nodes_from(range(len(index)))
    g.add_weighted_edges_from((u, v, x) for (u, v), x in arcs)
    groups = defaultdict(set)
    for i, c in enumerate(partition):
        groups[c].add(i)
    value = nx.community.modularity(g, list(groups.values()), weight="weight", resolution=gamma)
    assert value == pytest.approx(oracle_value(ref, gamma), abs=TOL)


@pytest.mark.parametrize("gamma", GAMMAS)
def test_scikit_network(ref, gamma):
    pytest.importorskip("sknetwork")
    import numpy as np
    from scipy import sparse
    from sknetwork.clustering import get_modularity
    index, arcs, partition, _, _ = ref
    n = len(index)
    adjacency = sparse.csr_matrix(([x for _, x in arcs], ([u for (u, _), _ in arcs], [v for (_, v), _ in arcs])),
                                  shape=(n, n))
    value = float(get_modularity(adjacency, np.asarray(partition), resolution=gamma))
    assert value == pytest.approx(oracle_value(ref, gamma), abs=TOL)


def _igraph(ref):
    ig = pytest.importorskip("igraph")
    index, arcs, _, _, _ = ref
    g = ig.Graph(n=len(index), edges=[uv for uv, _ in arcs], directed=True)
    g.es["weight"] = [x for _, x in arcs]
    return g


@pytest.mark.parametrize("gamma", GAMMAS)
def test_igraph(ref, gamma):
    g = _igraph(ref)
    value = g.modularity(ref[2], weights="weight", resolution=gamma, directed=True)
    assert value == pytest.approx(oracle_value(ref, gamma), abs=TOL)


def test_leidenalg(ref):
    la = pytest.importorskip("leidenalg")
    g = _igraph(ref)
    partition = la.ModularityVertexPartition(g, initial_membership=list(ref[2]), weights="weight")
    assert partition.quality() == pytest.approx(oracle_value(ref, 1.0), abs=TOL)
