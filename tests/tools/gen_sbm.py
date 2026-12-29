#!/usr/bin/env python3
"""Deterministic generator of directed planted-partition graphs (directed SBM).

Used to produce:
  * tests/data/sbm_planted_300.txt (+ .gt ground truth) for property tests;
  * larger graphs for tests/bench/ (generated on the fly, never versioned).

Only numpy's PCG64 generator is used: its stream is stable across numpy
versions, so a given (n, k, p_in, p_out, seed) always yields the same file.

Usage:
    python tests/tools/gen_sbm.py --nodes 300 --blocks 5 --avg-out-in 8 --avg-out-out 1 \
        --seed 42 --output tests/data/sbm_planted_300.txt
"""
import argparse

import numpy as np


def directed_sbm(n, k, avg_out_in, avg_out_out, seed):
    """Return (src, dst, membership) for a directed SBM with k equal blocks.

    Each node draws, in expectation, ``avg_out_in`` arcs towards its own block
    and ``avg_out_out`` arcs towards the other blocks (no self-loops, no
    multi-arcs).
    """
    rng = np.random.Generator(np.random.PCG64(seed))
    membership = np.arange(n) % k
    block_size = n // k
    p_in = avg_out_in / max(block_size - 1, 1)
    p_out = avg_out_out / max(n - block_size, 1)
    src, dst = [], []
    for u in range(n):
        draws = rng.random(n)
        same = membership == membership[u]
        prob = np.where(same, p_in, p_out)
        prob[u] = 0.0
        targets = np.nonzero(draws < prob)[0]
        src.extend([u] * len(targets))
        dst.extend(targets.tolist())
    return np.asarray(src), np.asarray(dst), membership


def sparse_directed_sbm(n, k, avg_out_in, avg_out_out, seed, exponent=2.5):
    """Degree-corrected directed SBM in O(n + m): usable up to millions of nodes.

    Every node u gets an out-propensity and an in-propensity theta, drawn from a
    Pareto law of tail exponent ``exponent`` (0 for homogeneous degrees), capped at
    sqrt(n) and normalised to mean 1. ``n * avg_out_in`` intra-block arcs and
    ``n * avg_out_out`` inter-block arcs (Poisson counts) get their source drawn
    proportionally to theta_out and their target proportionally to theta_in (within
    the source's block, or among the other blocks). Self-loops and duplicate arcs
    are dropped, so the average out-degree is slightly below the nominal one.

    Returns (src, dst, membership) as int64 numpy arrays, deterministic in seed.
    """
    rng = np.random.Generator(np.random.PCG64(seed))
    membership = np.arange(n) % k

    def propensity():
        if not exponent:
            return np.ones(n)
        theta = np.minimum(rng.pareto(exponent - 1.0, n) + 1.0, np.sqrt(n))
        return theta / theta.mean()

    theta_out, theta_in = propensity(), propensity()
    p_out = theta_out / theta_out.sum()

    # Intra-block arcs: target drawn among the members of the source's block.
    src_in = rng.choice(n, size=rng.poisson(n * avg_out_in), p=p_out)
    dst_in = np.empty_like(src_in)
    blocks = membership[src_in]
    by_block = np.argsort(blocks, kind="stable")  # rows of block b, in increasing order
    bounds = np.concatenate([[0], np.cumsum(np.bincount(blocks, minlength=k))])
    for b in range(k):
        rows = by_block[bounds[b]:bounds[b + 1]]
        members = np.arange(b, n, k)
        weights = theta_in[members]
        dst_in[rows] = members[rng.choice(len(members), size=len(rows), p=weights / weights.sum())]

    # Inter-block arcs: target drawn over all nodes, redrawn while it falls in the source's block.
    src_out = rng.choice(n, size=rng.poisson(n * avg_out_out), p=p_out)
    p_in = theta_in / theta_in.sum()
    dst_out = rng.choice(n, size=len(src_out), p=p_in)
    clash = membership[dst_out] == membership[src_out]
    while k > 1 and clash.any():
        dst_out[clash] = rng.choice(n, size=int(clash.sum()), p=p_in)
        clash = membership[dst_out] == membership[src_out]

    src = np.concatenate([src_in, src_out]).astype(np.int64)
    dst = np.concatenate([dst_in, dst_out]).astype(np.int64)
    keep = src != dst
    arcs = np.unique(src[keep] * n + dst[keep])
    return arcs // n, arcs % n, membership


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nodes", type=int, required=True)
    parser.add_argument("--blocks", type=int, required=True)
    parser.add_argument("--avg-out-in", type=float, default=8.0)
    parser.add_argument("--avg-out-out", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output", required=True)
    parser.add_argument("--ground-truth", help="defaults to <output without .txt>.gt")
    args = parser.parse_args()

    src, dst, membership = directed_sbm(args.nodes, args.blocks, args.avg_out_in, args.avg_out_out, args.seed)
    with open(args.output, "w") as f:
        for u, v in zip(src, dst):
            f.write(f"{u} {v}\n")
    gt = args.ground_truth or args.output.rsplit(".", 1)[0] + ".gt"
    with open(gt, "w") as f:
        for u, c in enumerate(membership):
            f.write(f"{u} {c}\n")


if __name__ == "__main__":
    main()
