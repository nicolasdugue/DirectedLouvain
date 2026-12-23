"""Tools of tests/bench/: sparse SBM generator, vectorised Q_d, and a smoke run of compare_speed.py."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from dlcli import DATA_DIR
from gen_sbm import sparse_directed_sbm
from oracle import directed_modularity as oracle_q
from oracle import read_edgelist

BENCH_DIR = Path(__file__).resolve().parent / "bench"
sys.path.insert(0, str(BENCH_DIR))

import compare_speed  # noqa: E402


@pytest.mark.parametrize("exponent", [0, 2.5])
def test_sparse_sbm_is_deterministic_and_simple(exponent):
    a = sparse_directed_sbm(2000, 10, 8.0, 2.0, seed=3, exponent=exponent)
    b = sparse_directed_sbm(2000, 10, 8.0, 2.0, seed=3, exponent=exponent)
    for x, y in zip(a, b):
        np.testing.assert_array_equal(x, y)
    src, dst, membership = a
    assert not (src == dst).any(), "self-loop"
    assert len(np.unique(src * 2000 + dst)) == len(src), "duplicate arc"
    intra = (membership[src] == membership[dst]).mean()
    assert 0.7 < intra < 0.9  # nominal 8 / (8 + 2)
    assert 8.0 < len(src) / 2000 <= 10.0  # nominal mean out-degree 10, minus dropped duplicates


@pytest.mark.parametrize("graph", ["karate_weighted.txt", "issue11_selfloops_weighted.txt", "big_ids.txt",
                                   "sinks_sources.txt", "fractional_weights.txt"])
def test_vectorised_modularity_matches_oracle(graph):
    src, dst, w = read_edgelist(DATA_DIR / graph)
    fast_src, fast_dst, fast_w = compare_speed.read_arcs(DATA_DIR / graph)
    np.testing.assert_array_equal(src, fast_src)
    np.testing.assert_array_equal(w, fast_w)
    nodes, s, d, wm = compare_speed.compact(src, dst, w)
    rng = np.random.default_rng(0)
    for k in (1, 2, 5):
        membership = rng.integers(0, k, len(nodes))
        expected = oracle_q(src, dst, w, {int(u): int(c) for u, c in zip(nodes, membership)})
        assert compare_speed.directed_modularity(s, d, wm, membership) == pytest.approx(expected, abs=1e-12)


def test_compare_speed_smoke(tmp_path):
    """Every installed method runs, and reports a partition whose Q_d is the oracle's.

    No address-space cap: the CI also runs this test against an ASan build of the CLI,
    which reserves terabytes of shadow memory and cannot start under RLIMIT_AS.
    """
    out = tmp_path / "bench.json"
    proc = subprocess.run([sys.executable, str(BENCH_DIR / "compare_speed.py"), "--graphs", "karate_weighted.txt",
                           "sbm:400", "--repeat", "2", "--timeout", "120", "--memory-limit", "0",
                           "--cache-dir", str(tmp_path), "--json", str(out)],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stderr
    report = json.loads(out.read_text())
    assert "directedlouvain-cli" in report["environment"]["versions"]
    runs = report["runs"]
    assert runs and all(r["status"] == "ok" for r in runs), [r for r in runs if r["status"] != "ok"]
    assert {r["graph"] for r in runs} == {"karate_weighted", "sbm:400"}
    for r in runs:
        assert r["algo_s"] >= 0 and r["prep_s"] >= 0
        assert 0.2 < r["q"] < 1.0, r  # both graphs have a community structure (sbm:400 has 2 blocks)
    assert "## Algorithm time" in proc.stdout
    assert not list(DATA_DIR.glob("*.bin")), "the benchmark must not write next to the corpus"
