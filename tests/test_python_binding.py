"""Le module Python (pybind11) donne les mêmes résultats que la CLI (roadmap issue 03).

Le module est construit par `cmake -B build -DDL_BUILD_PYTHON=ON` dans build/python/.
Ces tests sont ignorés s'il n'est pas importable (build sans l'option).
Le module affiche ses résultats sur la sortie standard (comportement historique) : on la
capture avec capfd et on la compare au golden de la CLI.
"""
import shutil
import sys

import pytest

from conftest import load_golden
from dlcli import DATA_DIR, REPO_ROOT, parse_stderr

for candidate in (REPO_ROOT / "build" / "python", REPO_ROOT / "build" / "python" / "Release"):
    if candidate.is_dir():
        sys.path.insert(0, str(candidate))
dl = pytest.importorskip("directedlouvain", reason="module Python non construit (-DDL_BUILD_PYTHON=ON)")


def copy_graph(name, tmp_path):
    shutil.copy(DATA_DIR / name, tmp_path / name)
    return str(tmp_path / name)


def test_deterministic_run_matches_cli_golden(tmp_path, capfd):
    """Mode -s (random=False) : même arbre et même modularité que le golden de la CLI."""
    community = dl.Community(copy_graph("karate_weighted.txt", tmp_path), random=False)
    capfd.readouterr()
    levels = community.run()
    out, _ = capfd.readouterr()
    summary, stdout = load_golden("karate_weighted")
    assert out == stdout
    assert levels == summary["stderr"]["levels_computed"]
    assert round(community.modularity(), 6) == summary["stderr"]["modularity"]


def test_seed_matches_cli_golden(tmp_path, capfd):
    """seed=42 en Python = -S 42 en CLI (même générateur, même mélange)."""
    community = dl.Community(copy_graph("karate_weighted.txt", tmp_path), seed=42)
    capfd.readouterr()
    community.run()
    out, _ = capfd.readouterr()
    _, stdout = load_golden("karate_weighted_seed42")
    assert out == stdout
    assert community.get_seed() == 42


def test_gamma_and_quality(tmp_path, capfd):
    community = dl.Community(copy_graph("karate_weighted.txt", tmp_path), gamma=0.5, random=False)
    community.run()
    summary, _ = load_golden("karate_weighted_gamma0.5_verbose")
    assert round(community.modularity(), 6) == summary["stderr"]["modularity"]
    assert round(community.quality(), 6) == summary["stderr"]["quality"]
    assert community.modularity(gamma=0.5) == pytest.approx(community.quality())


def test_levels_are_exposed(tmp_path, capfd):
    community = dl.Community(copy_graph("two_triangles_one_way.txt", tmp_path), random=False)
    community.run()
    last = community.last_level()
    assert sorted(last) == list(range(6))
    assert len(set(last.values())) == 2
    assert community.get_level(0) and isinstance(community.get_level(0), dict)
