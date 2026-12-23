# [Python binding](#pythonbinding)                       

---
## Install the `python` package

From the root of the repository (needs a C++ compiler and CMake ≥ 3.15; pybind11 is fetched
automatically):

    pip install .

Then `import directedlouvain` works from any directory. The compiled extension is
`directedlouvain._core`, wrapped by the pure-Python package in `python/directedlouvain/`.
For development, `cmake -B build -DDL_BUILD_PYTHON=ON && cmake --build build` builds the same
package in `build/python/` (use `PYTHONPATH=build/python`).

The library is minimalist on purpose, with the following methods:

+ `Community(filename, precision=0.0001, gamma=1, reproducibility=False, renumbering=True, random=True, seed=None)`:
  creates a `Community` object from a graph (edgelist or binary)
+ `run(verbose=False, display_level=-1, filename_part="")`: computes communities using Directed Louvain
  algorithm and returns the number of levels computed
+ `modularity(gamma=1)`: directed modularity of the last level; `quality()`: the optimised function (with the object's gamma)
+ `get_seed()`: seed of the random order (pass it back as `seed=` to replay the run)
+ `last_level()`, `get_level(level)`: dictionaries `node -> community`
+ `print_level(level)`: displays the community structure at some given level (between 0 and the value returned by run()-1, which is the last level of the structure)

More information about these methods (and their arguments) can be found inside the `python-use.py` file. 
