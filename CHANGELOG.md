# Changelog

All notable changes to this project are documented in this file.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Fixed
- Non-integer arc weights are no longer truncated to integers when computing the gain of
  modularity ([#33](https://github.com/nicolasdugue/DirectedLouvain/issues/33)). Weights in
  (0,1) were seen as 0 (nothing was merged) and weights such as 2.5 as 2, so the partition
  found depended on the scale of the weights. **Results previously obtained on graphs with
  non-integer weights may change** (the optimisation now uses the exact gains); results on
  unweighted graphs and on graphs with integer weights are unchanged.
