"""Le paquet Python donne les mêmes résultats que la CLI (roadmap issues 03 et 04).

Le paquet vient de `pip install .` (ou d'une wheel), sinon de `cmake -B build -DDL_BUILD_PYTHON=ON`
(build/python/). Ces tests sont ignorés s'il n'est pas importable.
Le module affiche ses résultats sur la sortie standard (comportement historique) : on la
capture avec capfd et on la compare au golden de la CLI.
"""
import shutil
import sys

import pytest

from conftest import load_golden
from dlcli import DATA_DIR, REPO_ROOT, parse_stderr

# Paquet installé (pip install / wheel) en priorité, sinon celui du build CMake (build/python/)
try:
    import directedlouvain as dl
except ImportError:
    if (REPO_ROOT / "build" / "python").is_dir():
        sys.path.insert(0, str(REPO_ROOT / "build" / "python"))
    dl = pytest.importorskip("directedlouvain", reason="paquet Python non construit (-DDL_BUILD_PYTHON=ON ou pip install .)")


def test_package_layout():
    """Le module compilé est directedlouvain._core ; le paquet Python l'enveloppe (issue 04)."""
    assert dl.Community is dl._core.Community
    assert isinstance(dl.__version__, str) and dl.__version__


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


def test_run_twice_on_the_same_object(tmp_path, capfd):
    """run() deux fois sur le même objet (issue 20c) : même résultat, et plus de fuite.

    Le second run() fuyait le dernier graphe agrégé, gardait les niveaux du premier et
    continuait la suite aléatoire au lieu de la rejouer.
    """
    community = dl.Community(copy_graph("karate_weighted.txt", tmp_path), seed=42)
    capfd.readouterr()
    levels = [community.run(), community.run()]
    out, _ = capfd.readouterr()
    _, stdout = load_golden("karate_weighted_seed42")
    assert out == stdout + stdout
    assert levels[0] == levels[1]
    first = [community.get_level(l) for l in range(levels[0])]
    q = community.modularity()
    community.run(display_level=-3)
    assert [community.get_level(l) for l in range(levels[0])] == first
    assert community.modularity() == q


def test_input_errors_are_python_exceptions(tmp_path):
    """Fichier mal formé -> ValueError, fichier absent -> RuntimeError (roadmap issue 20) :
    plus d'assert (absent en Release : graphe faux en silence) ni de crash de l'interpréteur."""
    bad = tmp_path / "bad.txt"
    bad.write_text("0 1\n1\n")
    with pytest.raises(ValueError, match=r"bad\.txt:2: expected"):
        dl.Community(str(bad))
    with pytest.raises(ValueError, match="contains no arc"):
        (tmp_path / "empty.txt").write_text("")
        dl.Community(str(tmp_path / "empty.txt"))
    with pytest.raises(RuntimeError, match="cannot open input file"):
        dl.Community(str(tmp_path / "missing.txt"))
    community = dl.Community(copy_graph("karate_weighted.txt", tmp_path), random=False)
    with pytest.raises(RuntimeError, match="cannot open partition file"):
        community.run(display_level=0, filename_part=str(tmp_path / "missing.part"))
