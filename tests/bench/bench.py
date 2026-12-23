#!/usr/bin/env python3
"""Time and peak-memory benchmark of the ``community`` binary on generated planted-partition graphs.

    python tests/bench/bench.py                 # default sizes: 10k nodes
    python tests/bench/bench.py --nodes 10000 100000 --repeat 3

Graphs are generated deterministically (tests/tools/gen_sbm.py) in a temporary
directory; nothing is versioned. Results are printed as a markdown table, ready
to paste in a PR ("Performance" section of the template). Linux/macOS only
(peak RSS via getrusage).
"""
import argparse
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

from dlcli import community_binary  # noqa: E402
from gen_sbm import directed_sbm  # noqa: E402


def run_once(graph: Path):
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    start = time.perf_counter()
    proc = subprocess.run([str(community_binary()), "-f", graph.name, "-s", "-l", "-1"], cwd=graph.parent,
                          capture_output=True, text=True)
    elapsed = time.perf_counter() - start
    if proc.returncode != 0:
        raise SystemExit(proc.stderr)
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    # ru_maxrss is the max over all children so far: only meaningful when it grows.
    scale = 1 if sys.platform == "darwin" else 1024  # bytes on macOS, KiB on Linux
    return elapsed, max(peak, before) * scale / 2**20


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--nodes", type=int, nargs="+", default=[10_000])
    parser.add_argument("--blocks", type=int, default=50)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    print("| nodes | arcs | time median (s) | peak RSS (MiB) |")
    print("|---|---|---|---|")
    with tempfile.TemporaryDirectory(prefix="dl-bench-") as tmp:
        for n in sorted(args.nodes):  # increasing sizes so that the max RSS is attributable
            src, dst, _ = directed_sbm(n, args.blocks, 8.0, 1.0, args.seed)
            graph = Path(tmp) / f"sbm_{n}.txt"
            graph.write_text("".join(f"{u} {v}\n" for u, v in zip(src.tolist(), dst.tolist())))
            runs = [run_once(graph) for _ in range(args.repeat)]
            print(f"| {n} | {len(src)} | {statistics.median(t for t, _ in runs):.3f} | {max(m for _, m in runs):.1f} |")


if __name__ == "__main__":
    main()
