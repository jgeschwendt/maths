"""The experiment end to end: Cremona's table → samples → models and controls → a committed summary.

`python -m learn.run --data <dir of allgens files> --out <dir>` writes results.json (every score) and positions.tsv
(test curves' true and guessed positions, for the page's figure). Samples are cached beside the data.
"""

import argparse
import functools
import hashlib
import itertools
import json
import math
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from learn import circle, model
from learn.circle import Floats
from learn.cremona import Curve, families, is_test, parse
from learn.curve import GEOMETRY, primes, sample

VALIDATION_SHARE = 10
SHOWN = 120

type Bools = NDArray[np.bool_]
type Arrays = dict[str, NDArray[Any]]


def load(data: Path) -> list[Curve]:
    """Every curve of every allgens file in the directory, in file order."""
    return [parse(line) for path in sorted(data.glob('allgens.*')) for line in path.read_text().splitlines()]


def samples(path: Path, ps: list[int], workers: int) -> dict[int, Arrays]:
    """Arrays per rank (1 and 2) for the first curve of each class in one allgens file."""
    chosen = [c for c in map(parse, path.read_text().splitlines()) if c.number == 1 and c.rank in {1, 2}]
    with ProcessPoolExecutor(workers) as pool:
        made = list(pool.map(sample, chosen, itertools.repeat(ps), chunksize=64))
    out = {}
    for rank in (1, 2):
        rows = [s for s in made if s.rank == rank]
        orbits, mask = circle.pad([s.orbit for s in rows])
        out[rank] = {
            'ap': np.stack([s.ap for s in rows]),
            'check': np.array([s.check for s in rows]),
            'components': np.array([s.components for s in rows]),
            'geometry': np.stack([s.geometry for s in rows]),
            'label': np.array([s.label for s in rows]),
            'mask': mask,
            'orbit': orbits,
            'target': np.array([s.target for s in rows]),
        }
    return out


def merge(parts: list[dict[int, Arrays]]) -> dict[int, Arrays]:
    """The files' arrays end to end, orbits padded to the widest."""
    out = {}
    for rank in (1, 2):
        width = max(p[rank]['orbit'].shape[1] for p in parts)
        out[rank] = {
            k: np.concatenate([p[rank][k] for p in parts]) for k in parts[0][rank] if k not in {'mask', 'orbit'}
        }
        out[rank]['orbit'] = np.concatenate(
            [np.pad(p[rank]['orbit'], ((0, 0), (0, width - p[rank]['orbit'].shape[1]), (0, 0))) for p in parts],
        )
        out[rank]['mask'] = np.concatenate(
            [np.pad(p[rank]['mask'], ((0, 0), (0, width - p[rank]['mask'].shape[1]))) for p in parts],
        )
    return out


def build(data: Path, curves: list[Curve], count: int, workers: int) -> dict[int, Arrays]:
    """Every file's samples (cached per file, so a stopped run resumes), each with its family and side."""
    family = families(curves)
    ps = primes(count)
    out = merge(
        [
            cached(data / f'samples-{count}' / f'{path.name}.npz', functools.partial(samples, path, ps, workers))
            for path in sorted(data.glob('allgens.*'))
        ],
    )
    for arrays in out.values():
        fam = [family[str(label).rstrip('0123456789')] for label in arrays['label']]
        arrays['family'] = np.array(fam)
        arrays['primes'] = np.array(ps)
        arrays['test'] = np.array([is_test(f) for f in fam])
    return out


def cached(path: Path, make: Callable[[], dict[int, Arrays]]) -> dict[int, Arrays]:
    """The arrays from `path` if present, else made and saved there."""
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        made = make()
        flat = {f'{rank}/{k}': v for rank, arrays in made.items() for k, v in arrays.items()}
        np.savez_compressed(path, allow_pickle=False, **flat)
    with np.load(path) as saved:
        out: dict[int, Arrays] = {1: {}, 2: {}}
        for key in saved.files:
            rank, name = key.split('/')
            out[int(rank)][name] = saved[key]
        return out


def is_validation(family: str) -> bool:
    """One training family in ten checks the network's epochs, by a hash salted apart from the test split's."""
    return int(hashlib.sha256(f'validation {family}'.encode()).hexdigest()[:8], 16) % VALIDATION_SHARE == 0


def inputs(arrays: Arrays, columns: str) -> Floats:
    """The model's input matrix: `all`, `geometry` (no a_p) or `leak` (log conductor and torsion order only)."""
    geometry = arrays['geometry']
    if columns == 'leak':
        return np.asarray(geometry[:, [0, 2]], dtype=np.float64)
    ap = arrays['ap'] / (2 * np.sqrt(arrays['primes']))
    return np.asarray(np.hstack([ap, geometry]) if columns == 'all' else geometry, dtype=np.float64)


def experiment(arrays: Arrays, fit: model.Fit, draws: int, grid: int) -> dict[str, Any]:
    """Every model and control on one rank's arrays; scores on the held-out families."""
    test = arrays['test']
    val = np.array([is_validation(f) for f in arrays['family']]) & ~test
    train = ~test & ~val
    orbit, mask = arrays['orbit'], arrays['mask']
    rng = np.random.default_rng(fit.seed)
    shuffle = rng.permutation(int(train.sum()))
    truth = (orbit[test], mask[test])
    guesses: dict[str, Floats] = {}
    weights: Floats = np.zeros(0)
    for columns in ('all', 'geometry', 'leak'):
        x_train, x_val, x_test = model.standardise(*(inputs(arrays, columns)[s] for s in (train, val, test)))
        if columns == 'all':
            weights = model.linear(x_train, orbit[train], mask[train], fit)
            guesses['linear'] = model.angles(model.apply_linear(weights, x_test))
            shuffled = model.mlp(
                (x_train, orbit[train][shuffle], mask[train][shuffle]),
                (x_val, orbit[val], mask[val]),
                fit,
            )
            guesses['shuffled'] = model.angles(model.apply_mlp(shuffled, x_test))
            layers = model.mlp((x_train, orbit[train], mask[train]), (x_val, orbit[val], mask[val]), fit)
            guesses['mlp'] = model.angles(model.apply_mlp(layers, x_test))
            importance = permutation(layers, x_test, truth, arrays['primes'].size, rng)
        else:
            layers = model.mlp((x_train, orbit[train], mask[train]), (x_val, orbit[val], mask[val]), fit)
            guesses[f'mlp-{columns}'] = model.angles(model.apply_mlp(layers, x_test))
    constant = circle.best_constant(orbit[train][:2000], mask[train][:2000], grid)
    guesses['constant'] = np.repeat(constant[None, :], int(test.sum()), axis=0)
    scores = {name: circle.score(g, *truth) for name, g in guesses.items()}
    scores['chance'] = circle.chance(*truth, draws, fit.seed)
    gain = circle.nearest(guesses['mlp'], *truth)[0] - circle.nearest(guesses['shuffled'], *truth)[0]
    return {
        'counts': {
            'test': int(test.sum()),
            'train': int(train.sum()),
            'validation': int(val.sum()),
        },
        'ellog_check_max': float(arrays['check'].max()),
        'egg_share': float(arrays['components'].mean()),
        'guesses': guesses,
        'linear_weights': interpret(weights, arrays['primes']),
        'mlp_minus_shuffled': {
            'mean': float(gain.mean()),
            'se': float(gain.std(ddof=1) / math.sqrt(len(gain))),
        },
        'permutation': importance,
        'scores': scores,
    }


def permutation(
    layers: model.Layers,
    x: Floats,
    truth: tuple[Floats, Bools],
    count: int,
    rng: np.random.Generator,
) -> dict[str, float]:
    """How much the network's test distance worsens when a block of inputs is shuffled across curves."""
    base = circle.score(model.angles(model.apply_mlp(layers, x)), *truth)['mean']
    blocks = {'a_p': list(range(count))} | {name: [count + i] for i, name in enumerate(GEOMETRY)}
    out = {}
    for name, cols in blocks.items():
        moved = x.copy()
        moved[:, cols] = x[rng.permutation(len(x))][:, cols]
        out[name] = circle.score(model.angles(model.apply_mlp(layers, moved)), *truth)['mean'] - base
    return out


def interpret(weights: Floats, ps: NDArray[np.int64]) -> dict[str, Any]:
    """The linear model's weight per input (norm over outputs; inputs are standardised), and the a_p share."""
    norms = np.linalg.norm(weights[:-1], axis=1)
    names = [f'a_{p}' for p in ps] + list(GEOMETRY)
    top = np.argsort(norms)[::-1][:10]
    return {
        'a_p_share': float((norms[: ps.size] ** 2).sum() / (norms**2).sum()),
        'top': [[names[i], float(norms[i])] for i in top],
    }


def positions(rank: int, arrays: Arrays, guesses: dict[str, Floats]) -> list[str]:
    """TSV rows for the figure: SHOWN test curves, each guess beside the true position nearest it."""
    test = arrays['test']
    orbit, mask = arrays['orbit'][test][:SHOWN], arrays['mask'][test][:SHOWN]
    rows: list[str] = []
    for name in ('mlp', 'shuffled'):
        guess = guesses[name][:SHOWN]
        truth = circle.aligned(guess, orbit, mask)
        for label, t, g in zip(arrays['label'][test][:SHOWN], truth, guess, strict=True):
            rows.extend(f'{rank}\t{name}\t{label}\t{k}\t{t[k]:.4f}\t{g[k]:.4f}' for k in range(rank))
    return rows


def main(argv: Sequence[str] | None = None) -> None:
    """Parse arguments, build or load the samples, run both ranks, write the summary."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--draws', type=int, default=20)
    parser.add_argument('--epochs', type=int, default=model.Fit.epochs)
    parser.add_argument('--grid', type=int, default=50)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--primes', type=int, default=1000)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    curves = load(args.data)
    data = build(args.data, curves, args.primes, args.workers)
    fit = model.Fit(epochs=args.epochs)
    summary: dict[str, Any] = {
        'conductor_max': max(c.conductor for c in curves),
        'fit': asdict(fit),
        'primes': args.primes,
    }
    rows = ['rank\tmodel\tlabel\tcoordinate\ttrue\tguess']
    for rank, arrays in data.items():
        found = experiment(arrays, fit, args.draws, args.grid)
        rows += positions(rank, arrays, found.pop('guesses'))
        summary[f'rank{rank}'] = found
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / 'results.json').write_text(json.dumps(summary, indent=2) + '\n')
    (args.out / 'positions.tsv').write_text('\n'.join(rows) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
