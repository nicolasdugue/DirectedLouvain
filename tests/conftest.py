import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent / "tools"))

from dlcli import CASES_FILE, GOLDEN_DIR, community_binary  # noqa: E402

CASES = json.loads(CASES_FILE.read_text())["cases"]
CASES_BY_ID = {c["id"]: c for c in CASES}


def pytest_sessionstart(session):
    # DL_PYTHON_ONLY=1: testing an installed wheel (tests/test_python_binding.py), no CLI needed
    if os.environ.get("DL_PYTHON_ONLY") == "1":
        return
    if not community_binary().exists():
        raise pytest.UsageError(
            f"binary under test not found: {community_binary()}\n"
            "Build it with `cmake -B build && cmake --build build` (repository root) or point DL_COMMUNITY_BIN to it."
        )


def load_golden(case_id):
    summary = json.loads((GOLDEN_DIR / f"{case_id}.json").read_text())
    stdout_file = GOLDEN_DIR / f"{case_id}.stdout"
    stdout = stdout_file.read_text() if stdout_file.exists() else None
    return summary, stdout


@pytest.fixture
def workdir(tmp_path):
    return tmp_path
