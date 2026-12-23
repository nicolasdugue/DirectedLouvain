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


# --------------------------------------------------------------------------- parser (roadmap issue 03)
# getopt_long (absent with MSVC) was replaced by a portable parser with the same syntax.

def test_missing_file_argument_is_a_clean_error(tmp_path):
    """Was a known bug (abort with std::out_of_range), fixed by the new parser."""
    proc = run(["-f"], tmp_path)
    assert proc.returncode == 1
    assert "-f|--file requires an argument" in proc.stderr


def test_missing_gamma_value_is_an_error(tmp_path):
    """Was a known bug (silently ignored), fixed by the new parser."""
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt", "-g"], tmp_path)
    assert proc.returncode == 1
    assert "-g|--gamma requires an argument" in proc.stderr


@pytest.mark.parametrize("variant", [
    ["-fkarate_weighted.txt", "-s", "-v", "-g0.5"],                    # value attached to a short option
    ["--file=karate_weighted.txt", "--sorted", "--verbose", "--gamma=0.5"],
    ["-f", "karate_weighted.txt", "-sv", "-g", "0.5"],                 # grouped flags
    ["--fi", "karate_weighted.txt", "--sort", "--verb", "--gam", "0.5"],  # unique prefixes (as getopt_long)
    ["-f", "karate_weighted.txt", "extra", "-s", "-v", "-g", "0.5"],   # non-option argument ignored
])
def test_option_syntaxes_are_equivalent(variant, tmp_path):
    (tmp_path / "karate_weighted.txt").write_text((DATA_DIR / "karate_weighted.txt").read_text())
    reference = run(["-f", "karate_weighted.txt", "-s", "-v", "-g", "0.5"], tmp_path)
    proc = run(variant, tmp_path)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout == reference.stdout


@pytest.mark.parametrize("args, message", [
    (["--unknown"], "Unknown option '--unknown'"),
    (["--re"], "Ambiguous option '--re'"),               # --renumbered / --reproducibility
    (["--verbose=yes"], "does not take an argument"),
    (["-q", "-v"], "-q|--precision requires an argument"),
    (["-l"], "-l|--level requires an argument"),
    (["-S"], "-S|--seed requires an argument"),
])
def test_parser_errors(args, message, tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt"] + args, tmp_path)
    assert proc.returncode == 1
    assert message in proc.stderr


def test_double_dash_ends_options(tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    proc = run(["-f", "g.txt", "-s", "--", "-z"], tmp_path)
    assert proc.returncode == 0, proc.stderr
