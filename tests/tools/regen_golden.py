#!/usr/bin/env python3
"""(Re)generate the golden reference files of tests/golden/.

    python tests/tools/regen_golden.py            # all cases of tests/cases.json
    python tests/tools/regen_golden.py karate_weighted issue11_selfloops

For each case it writes:
  * golden/<id>.stdout : the exact stdout of the binary (compared byte for byte);
  * golden/<id>.json   : a readable summary (levels, sizes, reported and oracle
    modularities) used by the property tests and to review changes in PRs.
and golden/_meta.json records which commit produced the references.

NEVER edit golden files by hand. Regenerating them means the program's behaviour
changed: the PR must say so and justify every modified file (see roadmap/WORKFLOW.md).
"""
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from dlcli import (CASES_FILE, DATA_DIR, GOLDEN_DIR, REPO_ROOT, community_binary,  # noqa: E402
                   compose_levels, parse_partition, parse_stderr, parse_tree, run_community)
from oracle import directed_modularity, read_edgelist  # noqa: E402


def load_cases():
    return json.loads(CASES_FILE.read_text())["cases"]


def gamma_of(options):
    return float(options[options.index("-g") + 1]) if "-g" in options else 1.0


def sha256(text):
    return hashlib.sha256(text.encode()).hexdigest()


def summarize(case, result):
    summary = {
        "id": case["id"],
        "graph": case["graph"],
        "graph_sha256": hashlib.sha256((DATA_DIR / case["graph"]).read_bytes()).hexdigest(),
        "options": case["options"],
        "expect": case.get("expect", "ok"),
        "returncode": result.returncode,
    }
    if summary["expect"] == "crash":
        # The exact signal of a crash (SIGSEGV -11, SIGABRT -6...) depends on the platform and
        # libc: only the fact that the run fails is part of the reference.
        summary["returncode"] = "nonzero"
        return summary

    info = parse_stderr(result.stderr)
    summary["stderr"] = {
        "levels_computed": info.levels_computed,
        "modularity": info.modularity,
        "quality": info.quality,
        "quality_gamma": info.quality_gamma,
        "seed": info.seed,
        "verbose_levels": info.verbose_levels,
    }
    summary["stdout_sha256"] = sha256(result.stdout)

    src, dst, w = read_edgelist(DATA_DIR / case["graph"])
    gamma = gamma_of(case["options"])
    if case["output"] == "tree":
        blocks = parse_tree(result.stdout)
        levels = compose_levels(blocks)
        summary["tree"] = {
            "blocks": len(blocks),
            "block_sizes": [len(b) for b in blocks],
            "communities_per_level": [len(set(p.values())) for p in levels],
            "oracle_modularity_per_level": [directed_modularity(src, dst, w, p, 1.0) for p in levels],
            "oracle_quality_per_level": [directed_modularity(src, dst, w, p, gamma) for p in levels],
        }
    else:
        part = parse_partition(result.stdout)
        summary["partition"] = {
            "nodes": len(part),
            "communities": len(set(part.values())),
            "oracle_modularity": directed_modularity(src, dst, w, part, 1.0),
            "oracle_quality": directed_modularity(src, dst, w, part, gamma),
        }
    return summary


def regenerate(case, workroot):
    result = run_community(case["graph"], case["options"], Path(workroot) / case["id"], case.get("extra_files"))
    expect = case.get("expect", "ok")
    if expect == "ok" and result.returncode != 0:
        raise SystemExit(f"[{case['id']}] unexpected failure (rc={result.returncode}):\n{result.stderr}")
    if expect == "crash" and result.returncode == 0:
        raise SystemExit(f"[{case['id']}] expected a crash but the run succeeded: update tests/cases.json")
    stdout_file = GOLDEN_DIR / f"{case['id']}.stdout"
    if expect == "ok":
        stdout_file.write_text(result.stdout)
    elif stdout_file.exists():
        stdout_file.unlink()
    summary = summarize(case, result)
    (GOLDEN_DIR / f"{case['id']}.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(f"[{case['id']}] rc={result.returncode} written")


def git_head():
    try:
        # Last commit that touched the program itself (not the tests): stable when only tests change.
        rev = subprocess.run(["git", "log", "-1", "--format=%H", "--", "src", "include", "Makefile", "CMakeLists.txt"], cwd=REPO_ROOT,
                             capture_output=True, text=True, check=True)
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "src", "include", "Makefile", "CMakeLists.txt"], cwd=REPO_ROOT,
                               capture_output=True, text=True, check=True)
        return rev.stdout.strip() + ("-dirty" if dirty.stdout.strip() else "")
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def main(argv):
    if not community_binary().exists():
        raise SystemExit(f"binary not found: {community_binary()} (run `make` or set DL_COMMUNITY_BIN)")
    GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
    cases = load_cases()
    wanted = set(argv)
    unknown = wanted - {c["id"] for c in cases}
    if unknown:
        raise SystemExit(f"unknown case ids: {sorted(unknown)}")
    with tempfile.TemporaryDirectory(prefix="dl-golden-") as workroot:
        for case in cases:
            if not wanted or case["id"] in wanted:
                regenerate(case, workroot)
    meta = {"source_commit": git_head(), "binary": str(community_binary().relative_to(REPO_ROOT))
            if community_binary().is_relative_to(REPO_ROOT) else str(community_binary())}
    (GOLDEN_DIR / "_meta.json").write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:])
