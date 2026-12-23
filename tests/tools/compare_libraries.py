#!/usr/bin/env python3
"""Compare DirectedLouvain with other libraries on the directed modularity.

    python tests/tools/compare_libraries.py                 # whole corpus, 10 runs per random method
    python tests/tools/compare_libraries.py --runs 20 --graphs karate_weighted.txt eu_core.txt

Two tables are printed (markdown):

1. "Same partition": the directed modularity Q_d (gamma = 1) of OUR partition (deterministic
   run, golden reference) as computed by each library. All values must agree: this checks
   that everybody implements the same definition (see also tests/test_crosslib.py).

2. "Partition found": the Q_d reached by each library's own algorithm, every partition being
   evaluated with the same oracle (tests/tools/oracle.py). Random methods are run --runs times
   with seeds 0..runs-1: mean and max are reported.

Optional libraries (skipped if missing): networkx, scikit-network, igraph, leidenalg.
Multi-arcs are merged (weights summed) before being handed to the other libraries, which is
equivalent for modularity.
"""
import argparse
import random
import statistics
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from dlcli import DATA_DIR, compose_levels, parse_stderr, parse_tree, run_community  # noqa: E402
from oracle import directed_modularity, read_edgelist  # noqa: E402

DEFAULT_GRAPHS = ["karate_weighted.txt", "two_triangles_one_way.txt", "sinks_sources.txt",
                  "issue11_selfloops_weighted.txt", "fractional_weights.txt", "big_ids.txt",
                  "sbm_planted_300.txt", "eu_core.txt", "polblogs.txt", "example_graph.txt"]


def optional(name):
    try:
        return __import__(name)
    except ImportError:
        return None


nx = optional("networkx")
ig = optional("igraph")
la = optional("leidenalg")
try:
    from scipy import sparse
    from sknetwork.clustering import Louvain as SkLouvain, get_modularity as sk_modularity
except ImportError:
    SkLouvain = sk_modularity = None


class Graph:
    """The same directed graph in every library's format (nodes indexed 0..n-1 by sorted label)."""

    def __init__(self, name):
        self.name = name
        src, dst, w = read_edgelist(DATA_DIR / name)
        self.src, self.dst, self.w = src, dst, w
        self.labels = sorted(set(src.tolist()) | set(dst.tolist()))
        self.index = {u: i for i, u in enumerate(self.labels)}
        merged = defaultdict(float)
        for u, v, x in zip(src.tolist(), dst.tolist(), w.tolist()):
            merged[(self.index[u], self.index[v])] += x
        self.arcs = sorted(merged.items())
        self.n = len(self.labels)
        self.multi_arcs = len(src) - len(self.arcs)

    def q(self, partition_by_index):
        """Oracle Q_d of a partition given as a sequence indexed 0..n-1."""
        return directed_modularity(self.src, self.dst, self.w,
                                   {u: partition_by_index[i] for u, i in self.index.items()})

    def networkx(self):
        g = nx.DiGraph()
        g.add_nodes_from(range(self.n))
        g.add_weighted_edges_from((u, v, x) for (u, v), x in self.arcs)
        return g

    def csr(self):
        rows = [u for (u, _), _ in self.arcs]
        cols = [v for (_, v), _ in self.arcs]
        return sparse.csr_matrix(([x for _, x in self.arcs], (rows, cols)), shape=(self.n, self.n))

    def igraph(self):
        g = ig.Graph(n=self.n, edges=[uv for uv, _ in self.arcs], directed=True)
        g.es["weight"] = [x for _, x in self.arcs]
        return g


# ----------------------------------------------------------------------------- table 1

def same_partition_row(graph, partition, reported):
    groups = defaultdict(set)
    for i, c in enumerate(partition):
        groups[c].add(i)
    row = {"DirectedLouvain (stderr, 6 décimales)": reported, "oracle Python": graph.q(partition)}
    if nx:
        row["networkx"] = nx.community.modularity(graph.networkx(), list(groups.values()), weight="weight")
    if sk_modularity:
        row["scikit-network"] = float(sk_modularity(graph.csr(), np.asarray(partition)))
    if ig:
        row["igraph"] = graph.igraph().modularity(list(partition), weights="weight", directed=True)
    if la and ig:
        g = graph.igraph()
        # NB: the `.modularity` property of leidenalg ignores weights; quality() is Q_d for this class.
        row["leidenalg"] = la.ModularityVertexPartition(g, initial_membership=list(partition),
                                                        weights="weight").quality()
    return row


# ----------------------------------------------------------------------------- table 2

def ours(graph, seed_count, workdir):
    det = run_community(graph.name, ["-s", "-l", "-1"], workdir / "det")
    to_idx = lambda part: [part[u] for u in graph.labels]  # noqa: E731
    results = {"DirectedLouvain (-s, déterministe)": [graph.q(to_idx(compose_levels(parse_tree(det.stdout))[-1]))]}
    runs = []
    for s in range(seed_count):
        r = run_community(graph.name, ["-l", "-1"], workdir / f"rand{s}")
        runs.append(graph.q(to_idx(compose_levels(parse_tree(r.stdout))[-1])))
    results["DirectedLouvain (aléatoire)"] = runs
    return results, det


def others(graph, seed_count):
    results = {}
    if nx:
        g = graph.networkx()
        values = []
        for s in range(seed_count):
            part = [0] * graph.n
            for c, nodes in enumerate(nx.community.louvain_communities(g, weight="weight", seed=s)):
                for u in nodes:
                    part[u] = c
            values.append(graph.q(part))
        results["networkx louvain_communities"] = values
    if SkLouvain:
        adjacency = graph.csr()
        results["scikit-network Louvain('dugue')"] = [
            graph.q(SkLouvain(modularity="dugue", shuffle_nodes=True, random_state=s).fit_predict(adjacency))
            for s in range(seed_count)]
    if ig:
        values = []
        for s in range(seed_count):
            random.seed(s)
            ig.set_random_number_generator(random)
            # igraph 1.0: on a directed graph, objective_function="modularity" does not optimise the
            # directed modularity. The directed modularity is the CPM objective with out-/in-strengths
            # as node weights and resolution 1/m.
            g = graph.igraph()
            m = sum(g.es["weight"])
            part = g.community_leiden(objective_function="CPM", weights="weight", resolution=1.0 / m,
                                      node_weights=g.strength(mode="out", weights="weight"),
                                      node_in_weights=g.strength(mode="in", weights="weight"),
                                      n_iterations=-1).membership
            values.append(graph.q(part))
        results["igraph community_leiden (CPM in/out, 1/m)"] = values
    if la and ig:
        results["leidenalg ModularityVertexPartition"] = [
            graph.q(la.find_partition(graph.igraph(), la.ModularityVertexPartition, weights="weight",
                                      seed=s).membership)
            for s in range(seed_count)]
    return results


# ----------------------------------------------------------------------------- output

def fmt(x):
    return "—" if x is None else f"{x:.6f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--graphs", nargs="+", default=DEFAULT_GRAPHS)
    parser.add_argument("--runs", type=int, default=10)
    args = parser.parse_args()

    graphs = [Graph(name) for name in args.graphs]
    table1, table2 = {}, {}
    with tempfile.TemporaryDirectory(prefix="dl-compare-") as tmp:
        for graph in graphs:
            found, det = ours(graph, args.runs, Path(tmp) / graph.name)
            found.update(others(graph, args.runs))
            table2[graph.name] = found
            det_partition = compose_levels(parse_tree(det.stdout))[-1]
            table1[graph.name] = same_partition_row(graph, [det_partition[u] for u in graph.labels],
                                                    parse_stderr(det.stderr).modularity)

    print("## 1. Q_d de la même partition (celle de DirectedLouvain -s), calculée par chaque librairie\n")
    columns = list(next(iter(table1.values())))
    print("| graphe | " + " | ".join(columns) + " | écart max |")
    print("|---" * (len(columns) + 2) + "|")
    for name, row in table1.items():
        exact = [v for k, v in row.items() if not k.startswith("DirectedLouvain")]
        spread = max(exact) - min(exact)
        print(f"| {name} | " + " | ".join(fmt(row.get(c)) for c in columns) + f" | {spread:.1e} |")

    print(f"\n## 2. Q_d de la partition trouvée par chaque méthode (oracle ; moyenne / max sur {args.runs} graines)\n")
    methods = list(next(iter(table2.values())))
    print("| méthode | " + " | ".join(g.name.replace(".txt", "") for g in graphs) + " |")
    print("|---" * (len(graphs) + 1) + "|")
    for method in methods:
        cells = []
        for g in graphs:
            values = table2[g.name].get(method)
            if not values:
                cells.append("—")
            elif len(values) == 1:
                cells.append(fmt(values[0]))
            else:
                cells.append(f"{statistics.mean(values):.4f} / {max(values):.4f}")
        print(f"| {method} | " + " | ".join(cells) + " |")
    multi = [f"{g.name} ({g.multi_arcs})" for g in graphs if g.multi_arcs]
    if multi:
        print(f"\nArcs multiples fusionnés pour les autres librairies : {', '.join(multi)}")


if __name__ == "__main__":
    main()
