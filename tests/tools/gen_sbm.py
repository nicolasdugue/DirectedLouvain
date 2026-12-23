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
