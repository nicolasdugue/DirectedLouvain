"""Seed et reproductibilité des exécutions aléatoires (roadmap issue 02).

En mode aléatoire (sans -s), l'ordre de visite des nœuds est mélangé. Depuis l'issue 02 :
  * le mélange est entièrement déterminé par un seed (option -S / --seed) ;
  * sans -S, un seed est tiré au hasard et toujours affiché sur stderr ("seed: N"),
    ce qui permet de rejouer n'importe quelle exécution ;
  * le générateur (mt19937_64) et le mélange (Fisher-Yates maison) sont portables :
    même seed => même résultat sous Linux, macOS et Windows. Les goldens *_seed* le vérifient
    une fois la CI multi-OS en place (issue 03).
"""
import json

import pytest

from conftest import CASES
from dlcli import DATA_DIR, compose_levels, parse_stderr, parse_tree, run_community
from oracle import directed_modularity, read_edgelist

CORPUS = sorted({case["graph"] for case in CASES if case.get("expect") != "crash"})


@pytest.mark.parametrize("graph", CORPUS)
def test_same_seed_same_result(graph, tmp_path):
    """Deux exécutions avec le même seed donnent exactement la même sortie, sur tout le corpus."""
    first = run_community(graph, ["-S", "2024", "-l", "-1"], tmp_path / "a")
    second = run_community(graph, ["-S", "2024", "-l", "-1"], tmp_path / "b")
    assert first.returncode == 0, first.stderr
    assert first.stdout == second.stdout
    assert parse_stderr(first.stderr).modularity == parse_stderr(second.stderr).modularity
    assert parse_stderr(first.stderr).seed == 2024


@pytest.mark.parametrize("graph", ["karate_weighted.txt", "eu_core.txt", "polblogs.txt"])
def test_drawn_seed_is_reported_and_replays_the_run(graph, tmp_path):
    """Sans -S, le seed tiré est affiché ; le repasser avec -S redonne la même partition."""
    drawn = run_community(graph, ["-l", "-1"], tmp_path / "drawn")
    seed = parse_stderr(drawn.stderr).seed
    assert seed is not None, drawn.stderr
    replay = run_community(graph, ["-S", str(seed), "-l", "-1"], tmp_path / "replay")
    assert replay.stdout == drawn.stdout


def test_different_seeds_give_different_partitions(tmp_path):
    """L'aléa n'est pas cassé : 20 seeds sur eu_core donnent au moins 2 partitions distinctes."""
    outputs = {run_community("eu_core.txt", ["-S", str(seed), "-l", "-1"], tmp_path / str(seed)).stdout
               for seed in range(20)}
    assert len(outputs) >= 2


def test_sorted_mode_has_no_seed(tmp_path):
    """-s (ordre 0..n-1, sans mélange) n'utilise pas de seed : rien n'est affiché."""
    result = run_community("karate_weighted.txt", ["-s"], tmp_path)
    assert parse_stderr(result.stderr).seed is None


def test_seed_is_ignored_in_sorted_mode(tmp_path):
    """-s l'emporte sur -S : la sortie est celle du mode déterministe."""
    sorted_only = run_community("karate_weighted.txt", ["-s", "-l", "-1"], tmp_path / "a")
    with_seed = run_community("karate_weighted.txt", ["-s", "-S", "3", "-l", "-1"], tmp_path / "b")
    assert with_seed.stdout == sorted_only.stdout


@pytest.mark.parametrize("value", ["abc", "-1", "1.5", "", "18446744073709551616"])
def test_invalid_seed_is_rejected(value, tmp_path):
    result = run_community("karate_weighted.txt", ["-S", value], tmp_path)
    assert result.returncode == 1
    assert "seed" in result.stderr.lower()


def test_largest_seed_is_accepted(tmp_path):
    result = run_community("karate_weighted.txt", ["-S", "18446744073709551615"], tmp_path)
    assert result.returncode == 0, result.stderr
    assert parse_stderr(result.stderr).seed == 2**64 - 1


@pytest.mark.slow
def test_quality_distribution_unchanged_by_new_generator(tmp_path):
    """(Lent.) Changer de générateur ne doit pas dégrader la qualité.

    tests/data/eu_core_quality_reference.json contient Q_d de 50 exécutions aléatoires
    faites AVANT l'issue 02 (ancien générateur, seed tiré de l'horloge). On compare avec
    50 exécutions du nouveau générateur (seeds 0..49) par un test de Kolmogorov-Smirnov :
    les deux échantillons doivent être compatibles (p > 0.01).
    """
    stats = pytest.importorskip("scipy.stats")
    reference = json.loads((DATA_DIR / "eu_core_quality_reference.json").read_text())
    src, dst, weights = read_edgelist(DATA_DIR / reference["graph"])
    qualities = []
    for seed in range(reference["runs"]):
        result = run_community(reference["graph"], ["-S", str(seed)] + reference["options"], tmp_path / str(seed))
        qualities.append(directed_modularity(src, dst, weights, compose_levels(parse_tree(result.stdout))[-1]))
    p_value = stats.ks_2samp(qualities, reference["directed_modularity"]).pvalue
    assert p_value > 0.01, (p_value, sum(qualities) / len(qualities))
