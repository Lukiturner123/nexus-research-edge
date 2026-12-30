# NEXUS Research EDGE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25802447.svg)](https://doi.org/10.5281/zenodo.25802447)

Project lead: [Younes Tajjiou](https://orcid.org/0009-0000-0913-1574)

> Bitte nutzt NEXUS für gute Zwecke. — Younes Tajjiou  
> Please use NEXUS for good. — Younes Tajjiou

Sequential boundary detection on finite grids. Development version of the EDGE component.

## Install from this directory
Use a new virtual environment, preferably Python 3.12. Install with
`python -m pip install .`, then run `python examples/demo.py` and
`python -m unittest discover -s tests -v`. If using the separate wheel, replace the dot with its file path.
See requirements-tested.txt for the tested dependency versions.

## Use
```python
from nexus_edge import NexusEdge
grid = [[i / 4, j / 4] for i in range(5) for j in range(5)]
engine = NexusEdge(grid)
point = engine.select([0, 4, 12, 20, 24], [-0.8, -0.5, -0.15, 0.2, 0.5])
print(point, grid[point])
```
Measure the returned point, append its index and observation, then call again.
Indices start at zero. Pass scalar measurements in exactly the same order as
their indices. Inputs are never standardized spatially. V3 used axes in [0,1].
A complete Cartesian grid gets consecutive axis edges, no diagonals. Otherwise
pass edges=[(i,j), ...] once per undirected pair. Threshold defaults to zero.
Label convention: observed <= threshold. Nonzero thresholds are an extension.

## Algorithm and scope
At each step fit a Matérn GP (nu 1.5, length scale 0.25 per dimension,
alpha 1e-8, normalized outputs, no kernel optimizer). Estimate the probability p
of falling at or below threshold. Score the expected count of directly confirmed
boundary edges (0.60), 4p(1-p) (0.25) and minimum Euclidean distance from
observed points (0.15). Min-max scale each component independently, using
zero for spans <= 1e-12. Break exact ties by lowest remaining row index.
The model requests marginal standard deviations. Pairwise distances still
use memory proportional to the product of observed and remaining counts
times dimension. No simulator, automatic stopping, META, HYBRID or STRADDLE.
The goal is direct boundary confirmation.

## License
Copyright (c) 2026 Younes Tajjiou. The EDGE package is licensed under the
MIT License (see LICENSE). The personal message above expresses a wish
and adds no license condition. Separately installed dependencies retain
their own licenses. Research archives and studies are outside this package.

## Citation and related research

Please cite the exact version used. See [CITATION.cff](CITATION.cff).

Tajjiou, Younes. *NEXUS Research EDGE* (0.1.0.dev6) [Computer software].

The following DOIs identify earlier reports. They do not identify this package.

- [V2.3 – Adaptive Szenarioauswahl mit ASSUME](https://doi.org/10.5281/zenodo.25510997) introduces the energy-market simulation setting.
- [V3 Revision 2 – Adaptive Scientific Investigation Engine](https://doi.org/10.5281/zenodo.25686382) compares selection strategies on finite grids and describes the EDGE method.
