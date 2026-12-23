"""Command-line contract of ``community`` (options and error handling)."""
import subprocess

import pytest

from dlcli import DATA_DIR, community_binary, parse_tree, run_community


def run(args, cwd):
    return subprocess.run([str(community_binary())] + args, cwd=cwd, capture_output=True, text=True)


def test_help(tmp_path):
    proc = run(["-h"], tmp_path)
    assert proc.returncode == 0
    assert "usage:" in proc.stderr + proc.stdout
    for option in ["-f", "-n", "-p", "-q", "-g", "-l", "-v", "-s", "-r"]:
        assert option in proc.stderr + proc.stdout


def test_no_argument_prints_usage(tmp_path):
    proc = run([], tmp_path)
    assert "usage:" in proc.stderr + proc.stdout


def test_unknown_option(tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt", "-z"], tmp_path)
    assert proc.returncode == 1
    assert "Unknown option" in proc.stderr


def test_bad_level_argument(tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt", "-l", "abc"], tmp_path)
    assert proc.returncode == 1
    assert "-l|--level" in proc.stderr


def test_long_options_equal_short_options(tmp_path):
    short = run_community("karate_weighted.txt", ["-s", "-l", "-1", "-g", "0.5"], tmp_path / "short")
    long_ = run_community("karate_weighted.txt", ["--sorted", "--level", "-1", "--gamma", "0.5"], tmp_path / "long")
    assert short.returncode == long_.returncode == 0
    assert short.stdout == long_.stdout


def test_default_level_is_full_tree(tmp_path):
    default = run_community("two_triangles_one_way.txt", ["-s"], tmp_path / "default")
    explicit = run_community("two_triangles_one_way.txt", ["-s", "-l", "-1"], tmp_path / "explicit")
    assert default.stdout == explicit.stdout
    assert len(parse_tree(default.stdout)) == 2


# --------------------------------------------------------------------------- known bugs (master@90edb0f)
# xfail(strict=True): when a bug is fixed the test XPASSes, which fails the suite on purpose:
# remove the marker in the PR that fixes it.

@pytest.mark.xfail(reason="KNOWN BUG: missing input file aborts on an assert instead of a clean error")
def test_missing_input_file_is_a_clean_error(tmp_path):
    proc = run(["-f", "does_not_exist.txt"], tmp_path)
    assert proc.returncode == 1
    # rc 1 alone is not enough: a sanitizer also exits with 1 when it catches the crash
    assert "does_not_exist.txt" in proc.stderr and "Sanitizer" not in proc.stderr


@pytest.mark.xfail(reason="KNOWN BUG: '-f' without value aborts with std::out_of_range")
def test_missing_file_argument_is_a_clean_error(tmp_path):
    proc = run(["-f"], tmp_path)
    assert proc.returncode == 1


@pytest.mark.xfail(reason="KNOWN BUG: '-g' without value is silently ignored")
def test_missing_gamma_value_is_an_error(tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt", "-g"], tmp_path)
    assert proc.returncode != 0
