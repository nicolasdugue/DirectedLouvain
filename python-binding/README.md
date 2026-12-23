# [Python binding](#pythonbinding)                       

---
## Build the `python` module

From the root of the repository (no submodule needed: pybind11 is found on the system or
downloaded over HTTPS by CMake):

    cmake -B build -DDL_BUILD_PYTHON=ON
    cmake --build build -j

The module is in `build/python/`. Add this directory to `PYTHONPATH` (or copy the `.so` file
next to your script), then `import directedlouvain`. A `pip install` is planned (roadmap issue 04).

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
