#!/usr/bin/env python3
"""Running-time benchmark: DirectedLouvain vs the Python libraries that optimise the directed modularity.

    python tests/bench/compare_speed.py                                  # default graphs, 3 runs each
    python tests/bench/compare_speed.py --graphs eu_core.txt sbm:10k sbm:100k sbm:1M --repeat 5 \\
        --json bench.json --plot bench.png
    python tests/bench/compare_speed.py --graphs /path/to/edges.txt --methods directedlouvain igraph-leiden

Methods (each one skipped if its library is not installed):

  directedlouvain      Python binding (`pip install .`, or build/python of `cmake -DDL_BUILD_PYTHON=ON`)
  directedlouvain-cli  `community` binary (same timers as the binding, measured by the binary itself)
  networkx             nx.community.louvain_communities on a DiGraph (pure Python)
  scikit-network       sknetwork.clustering.Louvain(modularity="dugue") on a CSR matrix (Cython)
  igraph-leiden        igraph community_leiden, CPM with out-/in-strengths and resolution 1/m (C)
  leidenalg            leidenalg.find_partition(ModularityVertexPartition) (C++)

The last two are Leiden, not Louvain: they optimise the same directed modularity Q_d with a
refinement step. Undirected-only implementations (python-louvain, igraph community_multilevel)
are not included: they optimise another objective.

Graphs: names of tests/data files, paths to edge lists ("src dst [weight]"), or `sbm:N`
(N may be written 10k, 1M...), a degree-corrected directed SBM (tests/tools/gen_sbm.py,
sparse_directed_sbm) cached in --cache-dir.

Protocol:
  * each (graph, method, seed) runs in a fresh Python process, with a --timeout; a method
    that times out or fails on a graph is not run on larger graphs;
  * "prep" = from the edge-list file on disk to the library's in-memory graph (reading,
    relabelling to 0..n-1, merging multi-arcs, building the object); for DirectedLouvain it
    is the constructor (reading + renumbering + CSR);
  * "algo" = the community detection call only; seeds 0..repeat-1, the median is reported;
  * Q_d (gamma = 1) of every partition is recomputed after timing by the same NumPy code, so
    that quality is compared on equal terms (time alone is meaningless);
  * peak RSS = maximum resident memory of the worker process (Python + library + graph);
    on Linux/macOS, address space is capped by --memory-limit (default 75 % of the RAM): a
    run that exceeds it is reported "out of memory" instead of swapping the machine;
  * thread pools (OpenMP / BLAS) are limited to --threads (default 1): all the methods
    compared here are sequential;
  * each library keeps its default stopping rule (listed in the report): the Leiden methods
    run 2 iterations, as in igraph and leidenalg (--leiden-iterations -1 iterates until the
    partition is stable, several times slower on large graphs); note that the
    DirectedLouvain binding defaults to precision 1e-4 and the CLI to 1e-6 (--dl-precision
    sets both);
  * DirectedLouvain writes <graph>.bin next to its input on every text load (part of its
    "prep"): its runs read the graph through a symbolic link in a throw-away directory, so
    that nothing is written next to the original file.
"""
import argparse
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1] / "tools"
sys.path.insert(0, str(TOOLS))

from dlcli import DATA_DIR, REPO_ROOT, community_binary, parse_partition  # noqa: E402
from gen_sbm import sparse_directed_sbm  # noqa: E402

DEFAULT_GRAPHS = ["eu_core.txt", "polblogs.txt", "sbm:10k", "sbm:100k"]
RESULT_TAG = "@@RESULT@@ "
PREP_TAG = "@@PREP@@ "

METHODS = {
    # name: (label, module to import, default stopping rule as documented by the library)
    "directedlouvain": ("DirectedLouvain (Python)", "directedlouvain", "precision 1e-4 (Q gain per pass)"),
    "directedlouvain-cli": ("DirectedLouvain (CLI)", None, "precision 1e-6 (Q gain per pass)"),
    "networkx": ("NetworkX Louvain", "networkx", "threshold 1e-7 (Q gain per level)"),
    "scikit-network": ("scikit-network Louvain", "sknetwork", "tol_optimization 1e-3, tol_aggregation 1e-3"),
    "igraph-leiden": ("igraph Leiden (CPM in/out)", "igraph", "n_iterations=2"),
    "leidenalg": ("leidenalg Leiden", "leidenalg", "n_iterations=2"),
}


# ============================================================================ shared helpers

def read_arcs(path):
    """Fast reader of a "src dst [weight]" edge list -> (src, dst, w) numpy arrays (labels as int64)."""
    with open(path) as f:
        ncols = next(len(line.split()) for line in f if line.strip())
    data = np.fromfile(path, sep=" ")
    if data.size % ncols:
        from oracle import read_edgelist  # irregular file: slow but exact reader
        return read_edgelist(path)
    data = data.reshape(-1, ncols)
    w = data[:, 2].copy() if ncols > 2 else np.ones(len(data))
    return data[:, 0].astype(np.int64), data[:, 1].astype(np.int64), w


def compact(src, dst, w):
    """Relabel nodes 0..n-1 (sorted labels) and merge multi-arcs (summing weights)."""
    nodes, inv = np.unique(np.concatenate([src, dst]), return_inverse=True)
    n, m = len(nodes), len(src)
    key = inv[:m].astype(np.int64) * n + inv[m:]
    arcs, arc_inv = np.unique(key, return_inverse=True)
    return nodes, arcs // n, arcs % n, np.bincount(arc_inv, weights=w)


def directed_modularity(src_idx, dst_idx, w, membership):
    """Q_d (gamma = 1) of ``membership`` (community of node i, i = 0..n-1); same convention as oracle.py."""
    m = w.sum()
    cs, cd = membership[src_idx], membership[dst_idx]
    k = int(membership.max()) + 1
    d_out = np.bincount(cs, weights=w, minlength=k)
    d_in = np.bincount(cd, weights=w, minlength=k)
    return float(w[cs == cd].sum() / m - (d_out * d_in).sum() / (m * m))


def membership_from_labels(nodes, by_label):
    """Membership array (index = position in ``nodes``) from a {original label: community} dict."""
    membership = np.full(len(nodes), -1, dtype=np.int64)
    membership[np.searchsorted(nodes, np.fromiter(by_label.keys(), np.int64, len(by_label)))] = \
        np.fromiter(by_label.values(), np.int64, len(by_label))
    if (membership < 0).any():
        raise RuntimeError(f"{int((membership < 0).sum())} nodes missing from the partition")
    return membership


def import_directedlouvain():
    try:
        import directedlouvain
    except ImportError:
        sys.path.insert(0, str(REPO_ROOT / "build" / "python"))
        import directedlouvain
    return directedlouvain


def library_version(method):
    """Version string of the library behind ``method``, or None if it is not importable."""
    try:
        if method == "directedlouvain":
            return import_directedlouvain().__version__
        if method == "directedlouvain-cli":
            binary = community_binary()  # $DL_COMMUNITY_BIN may lie outside the repository
            if not binary.is_file():
                return None
            resolved = binary.resolve()
            root = REPO_ROOT.resolve()
            return str(resolved.relative_to(root)) if resolved.is_relative_to(root) else str(resolved)
        if method == "scikit-network":
            import scipy  # noqa: F401
            import sknetwork
            return sknetwork.__version__
        if method == "leidenalg":
            import igraph  # noqa: F401
            import leidenalg
            return leidenalg.version
        return __import__(METHODS[method][1]).__version__
    except Exception:  # noqa: BLE001 - any failure means "not available"
        return None


# ============================================================================ worker (one run)

def run_worker(method, path, seed, precision=None, leiden_iterations=2):
    """Time one run in this process and return a JSON-able record."""
    if method == "directedlouvain-cli":
        return run_cli(path, seed, precision)

    t0 = time.perf_counter()
    if method == "directedlouvain":
        dl = import_directedlouvain()
        t0 = time.perf_counter()
        options = {} if precision is None else {"precision": precision}
        community = dl.Community(str(path), seed=seed, **options)
        t1 = time.perf_counter()
        print(f"{PREP_TAG}{t1 - t0}", flush=True)  # lets the driver tell a slow prep from a slow algo
        community.run(display_level=0)  # 0: print nothing (the default -1 prints every level)
        t2 = time.perf_counter()
        by_label = community.last_level()
        src, dst, w = read_arcs(path)
        nodes, s, d, wm = compact(src, dst, w)
        membership = membership_from_labels(nodes, by_label)
    else:
        if method == "networkx":
            import networkx as nx
        elif method == "scikit-network":
            from scipy import sparse
            from sknetwork.clustering import Louvain
        else:
            import random

            import igraph as ig
            if method == "leidenalg":
                import leidenalg as la
        t0 = time.perf_counter()
        src, dst, w = read_arcs(path)
        nodes, s, d, wm = compact(src, dst, w)
        n = len(nodes)
        if method == "networkx":
            graph = nx.DiGraph()
            graph.add_nodes_from(range(n))
            graph.add_weighted_edges_from(zip(s.tolist(), d.tolist(), wm.tolist()))
        elif method == "scikit-network":
            graph = sparse.csr_matrix((wm, (s, d)), shape=(n, n))
        else:
            graph = ig.Graph(n=n, edges=np.column_stack([s, d]).tolist(), directed=True)
            graph.es["weight"] = wm.tolist()
            if method == "igraph-leiden":
                out_strength = graph.strength(mode="out", weights="weight")
                in_strength = graph.strength(mode="in", weights="weight")
        t1 = time.perf_counter()
        print(f"{PREP_TAG}{t1 - t0}", flush=True)  # lets the driver tell a slow prep from a slow algo
        if method == "networkx":
            communities = nx.community.louvain_communities(graph, weight="weight", seed=seed)
        elif method == "scikit-network":
            labels = Louvain(modularity="dugue", shuffle_nodes=True, random_state=seed).fit_predict(graph)
        elif method == "igraph-leiden":
            random.seed(seed)  # python-igraph draws its random numbers from the `random` module
            # Directed modularity = CPM with out-/in-strengths as node weights and resolution 1/m
            # (objective_function="modularity" ignores the direction in igraph 1.0).
            labels = graph.community_leiden(objective_function="CPM", weights="weight",
                                            resolution=1.0 / float(wm.sum()), node_weights=out_strength,
                                            node_in_weights=in_strength,
                                            n_iterations=leiden_iterations).membership
        else:
            labels = la.find_partition(graph, la.ModularityVertexPartition, weights="weight", seed=seed,
                                       n_iterations=leiden_iterations).membership
        t2 = time.perf_counter()
        if method == "networkx":
            membership = np.empty(n, dtype=np.int64)
            for c, members in enumerate(communities):
                membership[list(members)] = c
        else:
            membership = np.asarray(labels, dtype=np.int64)

    return {"prep_s": t1 - t0, "algo_s": t2 - t1, "q": directed_modularity(s, d, wm, membership),
            "communities": int(len(np.unique(membership))), "peak_rss_mib": peak_rss_mib(children=False)}


_TIMER_RE = re.compile(r"^(loading graph|computing communities) in: ([0-9.]+) seconds", re.M)


def run_cli(path, seed, precision=None):
    cmd = [str(community_binary()), "-f", str(path), "-S", str(seed), "-l", "-2"]
    if precision is not None:
        cmd += ["-q", repr(precision)]
    start = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.perf_counter() - start
    if proc.returncode != 0:
        raise RuntimeError(proc.stderr.strip())
    timers = dict(_TIMER_RE.findall(proc.stderr))
    src, dst, w = read_arcs(path)
    nodes, s, d, wm = compact(src, dst, w)
    by_label = parse_partition(proc.stdout)
    membership = membership_from_labels(nodes, by_label)
    # main.cpp never resets its clock: "computing communities in" is the total since start-up
    # (loading + detection + printing the partition with -l -2, a slight overestimate).
    loading = float(timers["loading graph"])
    return {"prep_s": loading, "algo_s": float(timers["computing communities"]) - loading,
            "wall_s": wall, "q": directed_modularity(s, d, wm, membership),
            "communities": int(len(np.unique(membership))), "peak_rss_mib": peak_rss_mib(children=True)}


def peak_rss_mib(children):
    if not children:
        # Linux: VmHWM is reset by exec, whereas ru_maxrss of a forked child starts at the parent's peak.
        try:
            with open("/proc/self/status") as f:
                return next(int(line.split()[1]) for line in f if line.startswith("VmHWM:")) / 1024
        except (OSError, StopIteration):
            pass
    try:
        import resource
    except ImportError:  # Windows
        return None
    who = resource.RUSAGE_CHILDREN if children else resource.RUSAGE_SELF
    scale = 1 if sys.platform == "darwin" else 1024  # bytes on macOS, KiB on Linux
    return resource.getrusage(who).ru_maxrss * scale / 2**20


# ============================================================================ graphs

def parse_size(text):
    match = re.fullmatch(r"(\d+(?:\.\d+)?)([kKmM]?)", text)
    if not match:
        raise argparse.ArgumentTypeError(f"bad size {text!r}")
    return int(float(match.group(1)) * {"": 1, "k": 10**3, "m": 10**6}[match.group(2).lower()])


def resolve_graph(token, args):
    """Return (display name, path) for a graph token, generating synthetic graphs on demand."""
    if token.startswith("sbm:"):
        n = parse_size(token[4:])
        k = max(2, n // args.sbm_block_size)
        name = f"sbm_n{n}_k{k}_in{args.sbm_avg_in:g}_out{args.sbm_avg_out:g}_e{args.sbm_exponent:g}_s{args.sbm_seed}"
        path = Path(args.cache_dir) / f"{name}.txt"
        if not path.is_file():
            print(f"generating {path} ...", file=sys.stderr, flush=True)
            src, dst, _ = sparse_directed_sbm(n, k, args.sbm_avg_in, args.sbm_avg_out, args.sbm_seed,
                                              exponent=args.sbm_exponent)
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".part")
            np.savetxt(tmp, np.column_stack([src, dst]), fmt="%d")
            tmp.replace(path)
        return f"sbm:{token[4:]}", path
    path = Path(token)
    if not path.is_file() and (DATA_DIR / token).is_file():
        path = DATA_DIR / token
    if not path.is_file():
        raise SystemExit(f"graph not found: {token}")
    return path.name.removesuffix(".txt"), path.resolve()


# ============================================================================ driver

def run_isolated(method, path, seed, args):
    env = dict(os.environ)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env[var] = str(args.threads)
    with tempfile.TemporaryDirectory(prefix="dl-bench-run-") as tmp:
        if method.startswith("directedlouvain"):
            # DirectedLouvain writes <name>.bin next to its input: give it a private name.
            link = Path(tmp) / "graph.txt"
            try:
                link.symlink_to(path)
            except OSError:  # e.g. Windows without symlink privilege
                shutil.copyfile(path, link)
            path = link
        cmd = [sys.executable, __file__, "--worker", method, str(path), str(seed), repr(args.dl_precision),
               str(args.leiden_iterations)]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=args.timeout, env=env,
                                  preexec_fn=memory_cap(args.memory_limit))
        except subprocess.TimeoutExpired as exc:
            out = exc.stdout.decode() if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            prep = [float(line[len(PREP_TAG):]) for line in out.splitlines() if line.startswith(PREP_TAG)]
            detail = f"prep done in {prep[-1]:.1f} s" if prep else "during prep"
            return {"status": "timeout", "error": f"> {args.timeout:g} s ({detail})"}
    lines = [line for line in proc.stdout.splitlines() if line.startswith(RESULT_TAG)]
    if proc.returncode != 0 or not lines:
        last = (proc.stderr.strip().splitlines() or ["?"])[-1]
        if "ReserveShadowMemoryRange" in proc.stderr:  # ASan maps terabytes of shadow memory
            return {"status": "error", "error": "sanitizer build cannot start under the address-space cap: "
                                                "rerun with --memory-limit 0"}
        if re.search(r"MemoryError|bad_alloc|Cannot allocate|out of memory", proc.stderr, re.I):
            return {"status": "out of memory", "error": last}
        return {"status": "error", "error": last}
    return {"status": "ok", **json.loads(lines[-1][len(RESULT_TAG):])}


def default_memory_limit_gb():
    try:
        return round(0.75 * os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30, 1)
    except (AttributeError, ValueError, OSError):  # Windows
        return None


def memory_cap(limit_gb):
    """preexec_fn capping the address space of the worker (POSIX only)."""
    try:
        import resource
    except ImportError:
        return None
    if not limit_gb:
        return None
    limit = int(limit_gb * 2**30)
    return lambda: resource.setrlimit(resource.RLIMIT_AS, (limit, limit))


def environment(methods):
    cpu = platform.processor()
    try:
        with open("/proc/cpuinfo") as f:
            cpu = next(line.split(":", 1)[1].strip() for line in f if line.startswith("model name"))
    except (OSError, StopIteration):
        pass
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO_ROOT, capture_output=True,
                                text=True).stdout.strip()
    except OSError:
        commit = ""
    try:
        load = [round(x, 2) for x in os.getloadavg()]
    except (AttributeError, OSError):  # Windows
        load = None
    return {"date": datetime.now(timezone.utc).isoformat(timespec="seconds"), "cpu": cpu,
            "cpus": os.cpu_count(), "load_at_start": load,
            "platform": platform.platform(), "python": platform.python_version(), "commit": commit,
            "versions": {m: library_version(m) for m in methods}}


def summarize(records):
    ok = [r for r in records if r["status"] == "ok"]
    if not ok:
        return {"status": records[-1]["status"] if records else "skipped",
                "error": records[-1].get("error") if records else None}
    algo = [r["algo_s"] for r in ok]
    qs = [r["q"] for r in ok]
    rss = [r["peak_rss_mib"] for r in ok if r.get("peak_rss_mib") is not None]
    return {"status": "ok" if len(ok) == len(records) else "partial", "runs": len(ok),
            "prep_s": statistics.median(r["prep_s"] for r in ok), "algo_s": statistics.median(algo),
            "algo_min_s": min(algo), "algo_max_s": max(algo),
            "q_mean": statistics.mean(qs), "q_sd": statistics.stdev(qs) if len(qs) > 1 else 0.0,
            "q_max": max(qs), "communities": statistics.median(r["communities"] for r in ok),
            "peak_rss_mib": max(rss) if rss else None}


def fmt_time(x):
    if x is None:
        return "—"
    return f"{x * 1000:.1f} ms" if x < 1 else f"{x:.2f} s"


def markdown_report(env, graphs, table, methods, repeat):
    out = ["## Environment", "",
           f"- {env['date']} — commit `{env['commit']}` — Python {env['python']} — {env['platform']}",
           f"- CPU: {env['cpu']} ({env['cpus']} logical)"
           + (f" — load average at start {env['load_at_start'][0]} (1 min): other processes skew the times"
              if env["load_at_start"] and env["load_at_start"][0] > 1 else ""), "",
           "| method | version | default stopping rule |", "|---|---|---|"]
    out += [f"| {METHODS[m][0]} | {env['versions'][m] or 'not available'} | {METHODS[m][2]} |" for m in methods]

    reference = "directedlouvain" if "directedlouvain" in methods else methods[0]
    out += ["", f"## Algorithm time (median of {repeat} seeds; ratio = time / {METHODS[reference][0]})", "",
            "| method | " + " | ".join(f"{g['name']}<br>{g['nodes']:,} n / {g['arcs']:,} a" for g in graphs) + " |",
            "|---" * (len(graphs) + 1) + "|"]
    for m in methods:
        cells = []
        for g in graphs:
            row, ref = table[g["name"]][m], table[g["name"]].get(reference, {})
            if row["status"] not in ("ok", "partial"):
                cells.append(row["status"])
                continue
            cell = fmt_time(row["algo_s"])
            if m != reference and ref.get("algo_s"):
                cell += f" (×{row['algo_s'] / ref['algo_s']:.1f})"
            cells.append(cell)
        out.append(f"| {METHODS[m][0]} | " + " | ".join(cells) + " |")

    for g in graphs:
        out += ["", f"### {g['name']} — {g['nodes']:,} nodes, {g['arcs']:,} arcs", "",
                "| method | prep | algo median [min – max] | Q_d mean ± sd (max) | communities | peak RSS |",
                "|---|---|---|---|---|---|"]
        for m in methods:
            row = table[g["name"]][m]
            if row["status"] not in ("ok", "partial"):
                detail = f": {row['error']}" if row.get("error") else ""
                out.append(f"| {METHODS[m][0]} | {row['status']}{detail} | | | | |")
                continue
            rss = f"{row['peak_rss_mib']:.0f} MiB" if row["peak_rss_mib"] is not None else "—"
            note = f" ({row['runs']}/{repeat} runs)" if row["status"] == "partial" else ""
            out.append(f"| {METHODS[m][0]}{note} | {fmt_time(row['prep_s'])} | {fmt_time(row['algo_s'])} "
                       f"[{fmt_time(row['algo_min_s'])} – {fmt_time(row['algo_max_s'])}] | "
                       f"{row['q_mean']:.4f} ± {row['q_sd']:.4f} ({row['q_max']:.4f}) | "
                       f"{row['communities']:g} | {rss} |")
    return "\n".join(out)


# Categorical slots, fixed order (one colour per method, whatever the subset run).
COLORS = {"directedlouvain": "#257de0", "directedlouvain-cli": "#6a4ce2", "networkx": "#f47230",
          "scikit-network": "#00b894", "igraph-leiden": "#f2a600", "leidenalg": "#ee7fac"}


def plot(graphs, table, methods, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed: --plot ignored", file=sys.stderr)
        return
    fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=150)
    for m in methods:
        done = [g for g in graphs if table[g["name"]][m]["status"] in ("ok", "partial")]
        # Synthetic graphs form a size series (line); other graphs are isolated points (open markers).
        series = sorted((g["arcs"], table[g["name"]][m]["algo_s"]) for g in done if g["name"].startswith("sbm:"))
        others = [(g["arcs"], table[g["name"]][m]["algo_s"]) for g in done if not g["name"].startswith("sbm:")]
        if series:
            xs, ys = zip(*series)
            ax.plot(xs, ys, color=COLORS[m], linewidth=2, marker="o", markersize=6,
                    markeredgecolor="white", markeredgewidth=1.5, label=METHODS[m][0])
        if others:
            xs, ys = zip(*others)
            ax.plot(xs, ys, linestyle="none", marker="o", markersize=7, markerfacecolor="white",
                    markeredgecolor=COLORS[m], markeredgewidth=1.8,
                    label=None if series else METHODS[m][0])
    if any(not g["name"].startswith("sbm:") for g in graphs):
        ax.set_title("lines: synthetic SBM graphs · open markers: " +
                     ", ".join(g["name"] for g in graphs if not g["name"].startswith("sbm:")),
                     fontsize=9, color="#5c5c5c", loc="left")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("arcs")
    ax.set_ylabel("algorithm time, median (s)")
    ax.grid(True, which="major", color="#e4e4e4", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#9c9c9c")
    ax.tick_params(colors="#5c5c5c")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path)
    print(f"plot written to {path}", file=sys.stderr)


def main():
    if len(sys.argv) == 7 and sys.argv[1] == "--worker":
        precision = None if sys.argv[5] == "None" else float(sys.argv[5])
        record = run_worker(sys.argv[2], Path(sys.argv[3]), int(sys.argv[4]), precision, int(sys.argv[6]))
        print(RESULT_TAG + json.dumps(record), flush=True)
        return

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--graphs", nargs="+", default=DEFAULT_GRAPHS)
    parser.add_argument("--methods", nargs="+", choices=list(METHODS), default=list(METHODS))
    parser.add_argument("--repeat", type=int, default=3, help="seeds 0..repeat-1 (default 3)")
    parser.add_argument("--timeout", type=float, default=600, help="seconds per run (default 600)")
    parser.add_argument("--threads", type=int, default=1, help="OpenMP/BLAS threads (default 1)")
    parser.add_argument("--memory-limit", type=float, default=default_memory_limit_gb(),
                        help="address-space cap per run in GiB, 0 for none (default 75%% of the RAM)")
    parser.add_argument("--dl-precision", type=float,
                        help="DirectedLouvain precision for both the binding and the CLI (default: their own)")
    parser.add_argument("--leiden-iterations", type=int, default=2,
                        help="n_iterations of the Leiden methods (default 2, their own; -1: until stable)")
    parser.add_argument("--json", help="write raw results and environment to this file")
    parser.add_argument("--markdown", help="write the report to this file (it is always printed)")
    parser.add_argument("--plot", help="time vs arcs figure (png/svg/pdf; needs matplotlib)")
    parser.add_argument("--cache-dir", default=str(Path(tempfile.gettempdir()) / "directedlouvain-bench"),
                        help="where generated graphs are kept between runs")
    parser.add_argument("--sbm-block-size", type=int, default=200, help="nodes per planted block (default 200)")
    parser.add_argument("--sbm-avg-in", type=float, default=8.0, help="mean out-arcs inside the block (default 8)")
    parser.add_argument("--sbm-avg-out", type=float, default=2.0, help="mean out-arcs to other blocks (default 2)")
    parser.add_argument("--sbm-exponent", type=float, default=2.5,
                        help="degree tail exponent, 0 for homogeneous degrees (default 2.5)")
    parser.add_argument("--sbm-seed", type=int, default=42)
    args = parser.parse_args()

    if args.dl_precision is not None:
        for m in ("directedlouvain", "directedlouvain-cli"):
            METHODS[m] = (*METHODS[m][:2], f"precision {args.dl_precision:g} (--dl-precision)")
    if args.leiden_iterations != 2:
        for m in ("igraph-leiden", "leidenalg"):
            METHODS[m] = (*METHODS[m][:2], f"n_iterations={args.leiden_iterations} (--leiden-iterations)")
    methods = [m for m in args.methods if library_version(m) is not None]
    for m in sorted(set(args.methods) - set(methods)):
        print(f"{m}: library not available, skipped", file=sys.stderr)
    if not methods:
        raise SystemExit("no method available")

    graphs = []
    for token in args.graphs:
        name, path = resolve_graph(token, args)
        src, dst, w = read_arcs(path)
        nodes, s, _, _ = compact(src, dst, w)
        graphs.append({"name": name, "path": str(path), "nodes": len(nodes), "arcs": len(s)})
    graphs.sort(key=lambda g: g["arcs"])

    env = environment(methods)
    table, raw, dropped = {}, [], {}
    for g in graphs:
        table[g["name"]] = {}
        for m in methods:
            if m in dropped:
                table[g["name"]][m] = {"status": "skipped", "error": f"{dropped[m]} on a smaller graph"}
                continue
            records = []
            for seed in range(args.repeat):
                print(f"{g['name']:>24} {m:<20} seed {seed} ...", end=" ", file=sys.stderr, flush=True)
                rec = run_isolated(m, g["path"], seed, args)
                print(rec["status"] if rec["status"] != "ok" else f"{rec['algo_s']:.3f} s", file=sys.stderr)
                records.append(rec)
                raw.append({"graph": g["name"], "method": m, "seed": seed, **rec})
                if rec["status"] != "ok":
                    dropped[m] = rec["status"]
                    break
            table[g["name"]][m] = summarize(records)

    report = markdown_report(env, graphs, table, methods, args.repeat)
    print(report)
    if args.markdown:
        Path(args.markdown).write_text(report + "\n")
    if args.json:
        Path(args.json).write_text(json.dumps({"environment": env, "graphs": graphs, "summary": table,
                                               "runs": raw, "settings": vars(args)}, indent=1) + "\n")
    if args.plot:
        plot(graphs, table, methods, args.plot)


if __name__ == "__main__":
    main()
