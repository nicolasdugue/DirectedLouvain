# conda-forge recipe (roadmap issue 05, GitHub #20)

`meta.yaml` is a **draft** of the conda-forge recipe. It is not used by this repository's
build: conda-forge builds from the sdist published on PyPI.

## Procedure (maintainers)

1. **Prerequisite:** the sdist `directedlouvain-<version>.tar.gz` is on PyPI (roadmap issue 04,
   GitHub #19). It contains `tests/` (goldens, data) used by the recipe's tests.
2. Update `version` and `sha256` in `meta.yaml`:

       curl -sL https://pypi.org/packages/source/d/directedlouvain/directedlouvain-<version>.tar.gz | sha256sum

3. Add the GitHub login of the second maintainer (A. Perez) under `recipe-maintainers`.
4. Test locally (optional): `conda build packaging/conda-forge` or `rattler-build`.
5. Fork https://github.com/conda-forge/staged-recipes, copy `meta.yaml` to
   `recipes/directedlouvain/meta.yaml`, open the pull request and follow the reviewers.
   Every listed maintainer must comment to accept.
6. Once merged, conda-forge creates the `directedlouvain-feedstock` repository; a bot opens a
   pull request there at each new PyPI release.
7. Then, in this repository, add to the README:

       conda install -c conda-forge directedlouvain

## What the package contains

- the Python package `directedlouvain` (extension `directedlouvain._core`);
- the command-line tools `community` and `hierarchy` (the PyPI wheels only contain the
  Python package).

The recipe's tests check that the Python package and the installed CLI reproduce the golden
files of `tests/golden/` (identical on every platform since roadmap issues 02 and 03).
