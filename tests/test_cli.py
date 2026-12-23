"""Command-line contract of ``community`` (options and error handling)."""
import subprocess

import pytest

from dlcli import DATA_DIR, community_binary, compose_levels, parse_stderr, parse_tree, run_community
from oracle import directed_modularity, read_edgelist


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


# --------------------------------------------------------------------------- input errors (roadmap issue 20)
# Were asserts (gone in Release builds: silently wrong graph) or crashes. rc 1 alone is not
# enough: a sanitizer also exits with 1 when it catches a crash, hence the message checks.

def assert_clean_error(proc, *fragments):
    assert proc.returncode == 1, proc.stderr
    assert "Sanitizer" not in proc.stderr and "Assertion" not in proc.stderr
    for fragment in fragments:
        assert fragment in proc.stderr
    assert proc.stdout == ""


def test_missing_input_file_is_a_clean_error(tmp_path):
    """Was a known bug (abort on an assert, segfault in Release)."""
    assert_clean_error(run(["-f", "does_not_exist.txt"], tmp_path), "cannot open input file", "does_not_exist.txt")


def test_no_input_file_option_is_a_clean_error(tmp_path):
    assert_clean_error(run(["-s"], tmp_path), "-f|--file is required")


def test_missing_partition_file_is_a_clean_error(tmp_path):
    """Was silently ignored in Release (assert only)."""
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    assert_clean_error(run(["-f", "g.txt", "-p", "nope.part"], tmp_path), "cannot open partition file", "nope.part")


@pytest.mark.parametrize("content, message", [
    ("0 1\n1\n1 2\n", "g.txt:2: expected"),                 # Release used to reuse the previous dest
    ("0 1\n1 x\n", "g.txt:2: invalid node identifier 'x'"),
    ("0 1 0,5\n", "g.txt:1: invalid weight '0,5'"),
    ("0 1 -1\n", "g.txt:1: negative weight"),
    ("0 4294967296\n", "g.txt:1: node identifier '4294967296' is too large"),
    ("", "contains no arc"),                                    # was a segfault (empty graph)
    ("# only a comment\n\n", "contains no arc"),
])
def test_malformed_input_is_a_clean_error(content, message, tmp_path):
    (tmp_path / "g.txt").write_text(content)
    assert_clean_error(run(["-f", "g.txt", "-s"], tmp_path), message)
    assert not (tmp_path / "g.bin").exists()


def test_tab_separated_weights_are_read(tmp_path):
    """Tab-separated weights used to be dropped (strtok with " " after the first field)."""
    lines = (DATA_DIR / "karate_weighted.txt").read_text().splitlines()
    (tmp_path / "tabs.txt").write_text("".join("\t".join(line.split()) + "\r\n" for line in lines))
    (tmp_path / "spaces.txt").write_text("\n".join(lines) + "\n")
    tabs = run(["-f", "tabs.txt", "-s", "-l", "-1"], tmp_path)
    spaces = run(["-f", "spaces.txt", "-s", "-l", "-1"], tmp_path)
    assert tabs.returncode == spaces.returncode == 0, tabs.stderr
    assert tabs.stdout == spaces.stdout
    assert parse_stderr(tabs.stderr).modularity == parse_stderr(spaces.stderr).modularity


def test_comments_and_blank_lines_are_skipped(tmp_path):
    body = (DATA_DIR / "sinks_sources.txt").read_text()
    (tmp_path / "plain.txt").write_text(body)
    (tmp_path / "commented.txt").write_text("# SNAP-style header\n\n" + body.replace("\n", "\n\n", 1) + "% end\n")
    plain = run(["-f", "plain.txt", "-s", "-l", "-1"], tmp_path)
    commented = run(["-f", "commented.txt", "-s", "-l", "-1"], tmp_path)
    assert commented.returncode == 0, commented.stderr
    assert commented.stdout == plain.stdout


def test_repeated_self_loops_in_verbose_trace(tmp_path):
    """count_selfloops returned only the first copy of a repeated self-loop: the verbose
    "modularity increased from X" started from -7/81 instead of Q_d = 2/81."""
    (tmp_path / "dup.txt").write_text("0 0\n0 0\n0 1\n1 2\n2 0\n3 4\n4 5\n5 3\n2 3\n")
    src, dst, w = read_edgelist(tmp_path / "dup.txt")
    proc = run(["-f", "dup.txt", "-s", "-v", "-l", "-1"], tmp_path)
    assert proc.returncode == 0, proc.stderr
    first = parse_stderr(proc.stderr).verbose_levels[0]
    singletons = {u: u for u in range(6)}
    assert first["modularity_before"] == pytest.approx(directed_modularity(src, dst, w, singletons), abs=1e-6)
    assert first["modularity_before"] == pytest.approx(2 / 81, abs=1e-6)
    found = compose_levels(parse_tree(proc.stdout))[0]
    assert first["modularity_after"] == pytest.approx(directed_modularity(src, dst, w, found), abs=1e-6)


@pytest.mark.parametrize("args, message", [
    (["-g", "0,5"], "-g|--gamma expects a non-negative number (got '0,5'"),   # used to run with gamma = 0
    (["-g", "abc"], "-g|--gamma expects a non-negative number"),
    (["-g", "inf"], "-g|--gamma expects a non-negative number"),
    (["--gamma="], "-g|--gamma expects a non-negative number"),
    (["-q", "1e-3x"], "-q|--precision expects a non-negative number"),
    (["-l", "99999999999"], "-l|--level: value out of range"),               # used to overflow atoi
    (["--level="], "-l|--level expects a number"),                            # used to be level 0
])
def test_invalid_numeric_values_are_rejected(args, message, tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    assert_clean_error(run(["-f", "g.txt"] + args, tmp_path), message)


def test_valid_numeric_values_are_accepted(tmp_path):
    (tmp_path / "g.txt").write_text((DATA_DIR / "sinks_sources.txt").read_text())
    for args in (["-g", "0.5"], ["-g", "1e0"], ["-g", "0"], ["-q", "1e-6"], ["-l", "0"], ["-l", "-2"]):
        proc = run(["-f", "g.txt", "-s"] + args, tmp_path)
        assert proc.returncode == 0, (args, proc.stderr)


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
