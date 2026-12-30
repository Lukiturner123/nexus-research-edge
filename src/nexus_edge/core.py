# Copyright (c) 2026 Younes Tajjiou
import numpy as np
from scipy.special import ndtr
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern


def _grid(grid):
    x = np.array(grid, dtype=float, copy=True)
    if x.ndim != 2 or len(x) < 2 or not x.shape[1] or not np.isfinite(x).all():
        raise ValueError("Expected finite coordinates, shape (n >= 2, d >= 1)")
    if len(np.unique(x, axis=0)) != len(x):
        raise ValueError("Duplicate coordinates")
    return x


def grid_edges(grid):
    """Connect adjacent axis coordinates in a complete Cartesian product."""
    x = _grid(grid)
    axes = [np.unique(v, return_inverse=True) for v in x.T]
    from math import prod
    if prod(len(v) for v, _ in axes) != len(x):
        raise ValueError("Incomplete grid: supply explicit undirected edges")
    indices = np.column_stack([i for _, i in axes])
    lookup = {tuple(idx): i for i, idx in enumerate(indices)}
    pairs = []
    for i, idx in enumerate(indices):
        for axis in range(x.shape[1]):
            step = idx.copy()
            step[axis] += 1
            j = lookup.get(tuple(step))
            if j is not None:
                pairs.append((i, j))
    return np.asarray(pairs, dtype=int)


def _norm(v):
    span = v.max() - v.min()
    return np.zeros_like(v) if span <= 1e-12 else (v - v.min()) / span


class NexusEdge:
    """Fixed V3 settings. Input units are used directly, with no axis rescaling."""

    def __init__(self, grid, *, edges=None, threshold=0.0):
        self.grid = _grid(grid)
        e = grid_edges(self.grid) if edges is None else np.asarray(edges)
        if (e.ndim != 2 or e.shape[1] != 2 or e.dtype.kind not in 'iu'
                or not len(e) or e.min() < 0 or e.max() >= len(self.grid)
                or np.any(e[:, 0] == e[:, 1])
                or len(np.unique(np.sort(e, axis=1), axis=0)) != len(e)):
            raise ValueError("Expected distinct undirected pairs of valid node indices")
        self.edges = e.astype(int, copy=True)
        self.threshold = float(threshold)
        if not np.isfinite(self.threshold):
            raise ValueError("Expected a finite threshold")
        self.grid.flags.writeable = self.edges.flags.writeable = False

    def select(self, selected, observed):
        """Return the next original row index using only measured values."""
        s = np.asarray(selected)
        y = np.asarray(observed, dtype=float)
        if (s.ndim != 1 or s.dtype.kind not in 'iu' or not len(s)
                or len(s) >= len(self.grid) or s.min() < 0 or s.max() >= len(self.grid)
                or len(np.unique(s)) != len(s)):
            raise ValueError("Use unique measured indices and leave at least one candidate")
        if y.shape != s.shape or not np.isfinite(y).all():
            raise ValueError("Provide one finite value per measured index")
        x = self.grid
        known = np.zeros(len(x), bool)
        known[s] = True
        remaining = np.flatnonzero(~known)
        model = GaussianProcessRegressor(
            kernel=Matern(length_scale=[0.25] * x.shape[1], nu=1.5),
            alpha=1e-8, normalize_y=True, optimizer=None, random_state=42,
        ).fit(x[s], y)
        mean, sigma = model.predict(x[remaining], return_std=True)
        p = ndtr((self.threshold - mean) / np.maximum(sigma, 1e-12))
        # Count only edges with exactly one measured endpoint.
        a, b = self.edges.T
        mask = known[a] != known[b]
        a, b = a[mask], b[mask]
        measured = np.where(known[a], a, b)
        other = np.where(known[a], b, a)
        pos = np.searchsorted(remaining, other)
        below = np.zeros(len(x), bool)
        below[s] = y <= self.threshold
        boundary = np.zeros(len(remaining))
        np.add.at(boundary, pos, np.where(below[measured], 1 - p[pos], p[pos]))
        uncertainty = 4 * p * (1 - p)
        distance = np.linalg.norm(x[remaining, None, :] - x[s][None, :, :], axis=2).min(axis=1)
        score = 0.60 * _norm(boundary) + 0.25 * _norm(uncertainty) + 0.15 * _norm(distance)
        if not np.isfinite(score).all():
            raise ArithmeticError("Non-finite acquisition score")
        return int(remaining[np.argmax(score)])
