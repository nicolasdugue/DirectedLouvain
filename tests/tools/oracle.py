"""Independent reference implementation of directed modularity.

This module deliberately shares NO code with the C++ library: it is the
oracle against which the library's reported values are checked.

Directed (generalised) modularity, Arenas et al. 2007 / Dugué & Perez 2022:

    Q_d^gamma = sum_c [ w_in(c) / m  -  gamma * d_out(c) * d_in(c) / m^2 ]

where m is the total arc weight, w_in(c) the weight of arcs with both ends in
c, d_out(c) (resp. d_in(c)) the total out- (resp. in-) weight of nodes of c.
A self-loop u->u counts once in d_out(u), once in d_in(u) and once in w_in.
"""
from collections import defaultdict

import numpy as np


def read_edgelist(path):
    """Read an edgelist "src dst [weight]" as the C++ program does.

    Returns (src, dst, weight) as numpy arrays; labels are kept as python ints
    (original labels, no renumbering). Unweighted graphs get weight 1.
    """
    src, dst, w = [], [], []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts or parts[0][0] in "#%":   # blank line or comment, as in the C++ reader
                continue
            src.append(int(parts[0]))
            dst.append(int(parts[1]))
            w.append(float(parts[2]) if len(parts) > 2 else 1.0)
    return np.asarray(src, dtype=np.int64), np.asarray(dst, dtype=np.int64), np.asarray(w, dtype=float)


def nodes_of(src, dst):
    return set(src.tolist()) | set(dst.tolist())


def directed_modularity(src, dst, weight, partition, gamma=1.0):
    """Q_d^gamma of ``partition`` (dict label -> community) on the arc list."""
    m = float(weight.sum())
    if m == 0:
        return 0.0
    w_in = defaultdict(float)
    d_out = defaultdict(float)
    d_in = defaultdict(float)
    for u, v, w in zip(src.tolist(), dst.tolist(), weight.tolist()):
        cu, cv = partition[u], partition[v]
        d_out[cu] += w
        d_in[cv] += w
        if cu == cv:
            w_in[cu] += w
    communities = set(d_out) | set(d_in)
    return sum(w_in[c] / m - gamma * d_out[c] * d_in[c] / (m * m) for c in communities)
