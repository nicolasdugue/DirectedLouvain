"""Directed Louvain: community detection maximising directed modularity.

Reference: N. Dugué and A. Perez, "Direction matters in complex networks: A theoretical and
applied study for greedy modularity optimization", Physica A 603 (2022) 127798.

    >>> import directedlouvain as dl
    >>> community = dl.Community("graph.txt", seed=42)
    >>> levels = community.run()
    >>> community.modularity(), community.last_level()

The compiled extension is ``directedlouvain._core``; this pure-Python package wraps it so
that new features (graph inputs, results objects, adapters) can be added without recompiling.
"""
from ._core import Community

try:
    from ._version import version as __version__
except ImportError:  # built outside a git checkout / without setuptools-scm
    __version__ = "0.0.0+unknown"

__all__ = ["Community", "__version__"]
