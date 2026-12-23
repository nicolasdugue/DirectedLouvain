"""The Python oracle must itself be trustworthy: check it against NetworkX and hand computations."""
import networkx as nx
import numpy as np
import pytest

from dlcli import DATA_DIR
from oracle import directed_modularity, nodes_of, read_edgelist


def to_digraph(src, dst, w):
    g = nx.DiGraph()
    g.add_nodes_from(nodes_of(src, dst))
    for u, v, x in zip(src.tolist(), dst.tolist(), w.tolist()):
        assert not g.has_edge(u, v), "multi-arcs are not representable in nx.DiGraph"
        g.add_edge(u, v, weight=x)
    return g


@pytest.mark.parametrize("graph", ["karate_weighted.txt", "issue11_selfloops_weighted.txt", "sinks_sources.txt",
                                   "fractional_weights.txt", "sbm_planted_300.txt", "two_triangles_one_way.txt"])
@pytest.mark.parametrize("gamma", [0.5, 1.0, 2.0])
def test_oracle_matches_networkx(graph, gamma):
    src, dst, w = read_edgelist(DATA_DIR / graph)
    g = to_digraph(src, dst, w)
    rng = np.random.default_rng(0)
    nodes = sorted(g.nodes)
    for k in (1, 2, 3, len(nodes)):
        labels = rng.integers(0, k, size=len(nodes))
        partition = dict(zip(nodes, labels.tolist()))
        groups = [{u for u in nodes if partition[u] == c} for c in set(partition.values())]
        expected = nx.community.modularity(g, groups, weight="weight", resolution=gamma)
        assert directed_modularity(src, dst, w, partition, gamma) == pytest.approx(expected, abs=1e-12)


def test_oracle_hand_computed_sinks_sources():
    # 8 arcs; A={0,1,2}: 3 inner arcs, d_out=4, d_in=3; B={3,4,5,6}: 4 inner arcs, d_out=4, d_in=5
    # Q = 7/8 - (4*3 + 4*5)/64 = 0.375
    src, dst, w = read_edgelist(DATA_DIR / "sinks_sources.txt")
    part = {0: 0, 1: 0, 2: 0, 3: 1, 4: 1, 5: 1, 6: 1}
    assert directed_modularity(src, dst, w, part) == pytest.approx(0.375, abs=1e-15)


def test_oracle_selfloop_convention():
    # single node with a self-loop: everything inside, d_out = d_in = m -> Q = 1 - 1 = 0
    src, dst, w = read_edgelist(DATA_DIR / "single_node_selfloop.txt")
    assert directed_modularity(src, dst, w, {0: 0}) == 0.0
