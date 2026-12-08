"""Scores on the circle R/Z, each taken against the nearest equivalent answer.

A guess is scored against every target in its curve's orbit (signs, torsion translates and, at rank 2, equally
reduced bases) and keeps the best. That makes chance better than ¼: a uniform guess lands closer to the nearest of
several marks than to one. Chance is therefore computed per curve, never assumed.
"""

import numpy as np
from numpy.typing import NDArray

WITHIN = 0.05

type Floats = NDArray[np.float64]


def distance(a: Floats, b: Floats) -> Floats:
    """Circular distance on R/Z, elementwise, in [0, ½]."""
    d = np.abs(a - b) % 1.0
    return np.asarray(np.minimum(d, 1.0 - d), dtype=np.float64)


def pad(orbits: list[Floats]) -> tuple[Floats, NDArray[np.bool_]]:
    """Orbits of differing sizes, each (m, k), as one (n, M, k) array and its mask of real entries."""
    width = max(len(o) for o in orbits)
    k = orbits[0].shape[1]
    out = np.zeros((len(orbits), width, k))
    mask = np.zeros((len(orbits), width), dtype=bool)
    for i, o in enumerate(orbits):
        out[i, : len(o)] = o
        mask[i, : len(o)] = True
    return out, mask


def nearest(guess: Floats, orbits: Floats, mask: NDArray[np.bool_]) -> tuple[Floats, Floats]:
    """Per curve: the mean coordinate distance to the nearest orbit member, and that member's largest one."""
    d = distance(guess[:, None, :], orbits)
    mean = np.where(mask, d.mean(axis=2), np.inf)
    best = mean.argmin(axis=1)
    rows = np.arange(len(guess))
    return mean[rows, best], d[rows, best].max(axis=1)


def aligned(guess: Floats, orbits: Floats, mask: NDArray[np.bool_]) -> Floats:
    """Per curve, the orbit member nearest the guess: the truth as the guess is judged against it."""
    d = np.where(mask, distance(guess[:, None, :], orbits).mean(axis=2), np.inf)
    return orbits[np.arange(len(guess)), d.argmin(axis=1)]


def score(guess: Floats, orbits: Floats, mask: NDArray[np.bool_]) -> dict[str, float]:
    """Mean distance, its standard error, and the share whose every coordinate is within WITHIN."""
    mean, worst = nearest(guess, orbits, mask)
    return {
        'mean': float(mean.mean()),
        'se': float(mean.std(ddof=1) / np.sqrt(len(mean))),
        'within': float((worst <= WITHIN).mean()),
    }


def chance(orbits: Floats, mask: NDArray[np.bool_], draws: int, seed: int) -> dict[str, float]:
    """The score of uniform random guesses, `draws` per curve, averaged: the floor every model must clear."""
    rng = np.random.default_rng(seed)
    runs = [score(rng.random(orbits.shape[::2]), orbits, mask) for _ in range(draws)]
    return {key: float(np.mean([r[key] for r in runs])) for key in runs[0]}


def best_constant(orbits: Floats, mask: NDArray[np.bool_], steps: int) -> Floats:
    """The single guess, on a grid of `steps` per coordinate, nearest the training curves on average."""
    k = orbits.shape[2]
    axes = np.meshgrid(*[np.arange(steps) / steps] * k, indexing='ij')
    grid = np.stack([a.ravel() for a in axes], axis=1)
    totals = [nearest(np.repeat(g[None, :], len(orbits), axis=0), orbits, mask)[0].mean() for g in grid]
    return np.asarray(grid[int(np.argmin(totals))], dtype=np.float64)
