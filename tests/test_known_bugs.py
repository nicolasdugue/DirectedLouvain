"""Algorithmic bugs found while building the harness (master@90edb0f).

Each test states the CORRECT behaviour and is marked xfail(strict=True): it
documents the bug today and turns red (XPASS) as soon as a fix lands, so that
the fixing PR removes the marker. The remaining crash case (-p) is frozen in
tests/cases.json with "expect": "crash"; input errors are tested in test_cli.py.
"""
import subprocess

import pytest

from dlcli import DATA_DIR, community_binary, compose_levels, parse_tree, run_community
from oracle import directed_modularity, read_edgelist


@pytest.mark.xfail(reason="KNOWN BUG: Graph::get_weighted_{out,in}_neighbor return unsigned int, "
                          "so weights < 1 are truncated to 0 and nothing is ever merged")
def test_fractional_weights_are_not_truncated(tmp_path):
    src, dst, w = read_edgelist(DATA_DIR / "fractional_weights.txt")
    obvious = {0: 0, 1: 0, 2: 0, 3: 1, 4: 1, 5: 1}
    q_obvious = directed_modularity(src, dst, w, obvious)
    assert q_obvious > 0.3

    result = run_community("fractional_weights.txt", ["-s", "-l", "-1"], tmp_path)
    found = compose_levels(parse_tree(result.stdout))[-1]
    assert directed_modularity(src, dst, w, found) >= q_obvious - 1e-9


@pytest.mark.xfail(reason="KNOWN BUG: weights are truncated (see above): scaling them changes the result")
def test_weight_scaling_invariance(tmp_path):
    """Modularity is invariant when all weights are multiplied by a constant; so must be the result."""
    lines = (DATA_DIR / "issue11_selfloops_weighted.txt").read_text().splitlines()
    scaled = "".join(f"{u} {v} {float(x) / 10}\n" for u, v, x in (line.split() for line in lines))
    (tmp_path / "scaled.txt").write_text(scaled)
    ref = run_community("issue11_selfloops_weighted.txt", ["-s", "-l", "-1"], tmp_path / "ref")
    proc = subprocess.run([str(community_binary()), "-f", "scaled.txt", "-s", "-l", "-1"], cwd=tmp_path,
                          capture_output=True, text=True)
    assert proc.returncode == 0
    assert parse_tree(proc.stdout) == parse_tree(ref.stdout)
