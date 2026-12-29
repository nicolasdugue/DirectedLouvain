"""Non-regression: the binary must reproduce the golden references exactly.

A failure here means the program's behaviour changed. If the change is
intended, regenerate with tests/tools/regen_golden.py and justify every modified
golden file in the PR (roadmap/WORKFLOW.md, section 2.3).
"""
import pytest

from conftest import CASES, load_golden
from dlcli import parse_stderr, run_community


@pytest.mark.parametrize("case", CASES, ids=[c["id"] for c in CASES])
def test_golden(case, workdir):
    golden, golden_stdout = load_golden(case["id"])
    assert golden["options"] == case["options"], "cases.json changed: regenerate the golden file"

    result = run_community(case["graph"], case["options"], workdir, case.get("extra_files"))

    if case.get("expect", "ok") == "crash":
        # Known bug frozen as is. When it gets fixed, this assertion fails on purpose:
        # remove "expect": "crash" from tests/cases.json and regenerate the golden.
        assert result.returncode != 0, "known crash no longer happens: update tests/cases.json"
        return

    assert result.returncode == 0, result.stderr
    assert result.stdout == golden_stdout, "stdout differs from golden reference"

    info = parse_stderr(result.stderr)
    expected = golden["stderr"]
    assert info.levels_computed == expected["levels_computed"]
    assert info.modularity == expected["modularity"]
    assert info.quality == expected.get("quality")
    assert info.quality_gamma == expected.get("quality_gamma")
    assert info.seed == expected.get("seed")
    assert info.verbose_levels == expected["verbose_levels"]
