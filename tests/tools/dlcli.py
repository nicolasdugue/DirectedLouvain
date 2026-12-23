"""Helpers to run the ``community`` binary and parse what it prints.

The binary writes side files next to its input (``<name>.bin``, and
``*_renum*`` files with ``-r``), so every run happens on a copy of the inputs
inside a scratch directory: the test corpus is never modified.
"""
import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "tests" / "data"
GOLDEN_DIR = REPO_ROOT / "tests" / "golden"
CASES_FILE = REPO_ROOT / "tests" / "cases.json"


def community_binary() -> Path:
    """Path to the binary under test: $DL_COMMUNITY_BIN, else bin/community (make),
    else build/bin/community (cmake -B build). On Windows the .exe suffix is added."""
    if "DL_COMMUNITY_BIN" in os.environ:
        return Path(os.environ["DL_COMMUNITY_BIN"])
    suffix = ".exe" if os.name == "nt" else ""
    candidates = [REPO_ROOT / "bin" / f"community{suffix}",
                  REPO_ROOT / "build" / "bin" / f"community{suffix}",
                  REPO_ROOT / "build" / "bin" / "Release" / f"community{suffix}"]
    return next((c for c in candidates if c.exists()), candidates[0])


@dataclass
class RunResult:
    args: List[str]
    returncode: int
    stdout: str
    stderr: str
    workdir: Path


def run_community(graph: str, options: List[str], workdir: Path, extra_files: Optional[List[str]] = None,
                  timeout: float = 600) -> RunResult:
    """Copy ``graph`` (relative to tests/data) and ``extra_files`` into ``workdir`` and run the binary there.

    Options referring to extra files (e.g. ``-p karate_halves.part``) must use
    their basename: the copies sit next to the graph in ``workdir``.
    """
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    for name in [graph] + list(extra_files or []):
        shutil.copy(DATA_DIR / name, workdir / Path(name).name)
    args = [str(community_binary()), "-f", Path(graph).name] + list(options)
    proc = subprocess.run(args, cwd=workdir, capture_output=True, text=True, timeout=timeout)
    return RunResult(args=args, returncode=proc.returncode, stdout=proc.stdout, stderr=proc.stderr, workdir=workdir)


# --------------------------------------------------------------------------- stdout

Block = List[Tuple[int, int]]


def parse_tree(stdout: str) -> List[Block]:
    """Parse the ``.tree`` format: blocks of "node community" lines, each block preceded by "-1 -1".

    Block 0 maps original labels to level-0 communities; block k (k>0) maps
    level-(k-1) communities to level-k communities.
    """
    blocks: List[Block] = []
    for line in stdout.splitlines():
        parts = line.split()
        if not parts:
            continue
        u, c = int(parts[0]), int(parts[1])
        if (u, c) == (-1, -1):
            blocks.append([])
            continue
        if not blocks:
            raise ValueError("tree output does not start with a '-1 -1' separator")
        blocks[-1].append((u, c))
    return blocks


def parse_partition(stdout: str) -> Dict[int, int]:
    """Parse a single "node community" listing (output of ``-l -2``)."""
    part = {}
    for line in stdout.splitlines():
        parts = line.split()
        if parts:
            part[int(parts[0])] = int(parts[1])
    return part


def compose_levels(blocks: List[Block]) -> List[Dict[int, int]]:
    """Partition of the ORIGINAL nodes at every level, by composing the tree blocks."""
    levels: List[Dict[int, int]] = []
    current: Dict[int, int] = {}
    for k, block in enumerate(blocks):
        mapping = dict(block)
        if k == 0:
            current = mapping
        else:
            current = {u: mapping[c] for u, c in current.items()}
        levels.append(dict(current))
    return levels


# --------------------------------------------------------------------------- stderr

@dataclass
class StderrInfo:
    levels_computed: Optional[int] = None
    modularity: Optional[float] = None
    quality: Optional[float] = None
    quality_gamma: Optional[float] = None
    seed: Optional[int] = None
    verbose_levels: List[dict] = field(default_factory=list)


_LEVEL_RE = re.compile(r"^level (\d+):$")
_SIZE_RE = re.compile(r"^\s*network size: (\d+) nodes, (\d+) arcs, ([0-9.eE+-]+) weight\.$")
_MOD_INC_RE = re.compile(r"^\s*(?:modularity|quality \(gamma=[0-9.eE+-]+\)) increased from ([0-9.eE+-]+) to ([0-9.eE+-]+)$")
_QUALITY_RE = re.compile(r"^quality \(gamma=([0-9.eE+-]+)\): ([0-9.eE+-]+)$")


def parse_stderr(stderr: str) -> StderrInfo:
    """Extract the deterministic part of stderr (timings are ignored)."""
    info = StderrInfo()
    for line in stderr.splitlines():
        if line.endswith("computed") and line[: -len("computed")].isdigit():
            info.levels_computed = int(line[: -len("computed")])
        elif line.startswith("seed: "):
            info.seed = int(line.split(": ", 1)[1])
        elif line.startswith("modularity: "):
            info.modularity = float(line.split(": ", 1)[1])
        elif _QUALITY_RE.match(line):
            gamma, value = _QUALITY_RE.match(line).groups()
            info.quality_gamma, info.quality = float(gamma), float(value)
        elif _LEVEL_RE.match(line):
            info.verbose_levels.append({"level": int(_LEVEL_RE.match(line).group(1))})
        elif _SIZE_RE.match(line) and info.verbose_levels:
            n, a, w = _SIZE_RE.match(line).groups()
            info.verbose_levels[-1].update(nodes=int(n), arcs=int(a), weight=float(w))
        elif _MOD_INC_RE.match(line) and info.verbose_levels:
            before, after = _MOD_INC_RE.match(line).groups()
            info.verbose_levels[-1].update(modularity_before=float(before), modularity_after=float(after))
    return info
