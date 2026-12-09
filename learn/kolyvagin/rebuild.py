"""Rebuild E(Q) from shadows alone: Kolyvagin classes as sieve conditions, never the known generators.

`python -m kolyvagin.rebuild --data <allgens> --out <dir> --cache <dir>` computes, for every (curve, D, ℓ) of
`run.CURVES`, the derived point's images at thirty split primes per p (`shadows.tsv`), then searches rational
points by naive height three ways — blind, the standard sieve at the shadows' primes, and the shadows' own
conditions — and rebuilds a basis from what the conditioned search finds and the regulator BSD predicts
(`ladder.tsv`, `rebuild.json`). Cremona's generators are read only to judge the result, and their naive heights
go to `generators.tsv` for the figure.
"""

import argparse
import json
import math
import time
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, cast

from kolyvagin import heegner, run, sieve
from kolyvagin.heegner import Gen, pari
from kolyvagin.sieve import Ainvs, Fibre, Mask, Point
from learn.cremona import parse

INDEPENDENT = 1e-9  # a height-matrix determinant above this: two points independent
LADDER = 10**4
SHADOW_HEADER = 'curve\td\tell\tp\tq\tx\ty'
LADDER_HEADER = 'curve\th\tblind\tstandard\tline\tcoset\tjoint\tpoints'


def compute(line: str, d: int, ell: int, ps: Sequence[int]) -> dict[str, Any]:
    """K_ℓ once, then the shadow at each p: the derived point at thirty split primes, nothing of E(Q)."""
    start = time.monotonic()
    e = pari.ellinit(list(parse(line).ainvs))
    field = heegner.field(e, parse(line).conductor, d, ell, run.DIGITS)
    out: dict[str, Any] = {'degree': int(pari.poldegree(field.z)), 'digits': field.digits, 'p': {}}
    for p in ps:
        s = heegner.shadow(field, p, run.ROWS)
        out['p'][str(p)] = {'images': s.images, 'primes': s.primes, 'traces_vanish': s.traces_vanish}
    out['seconds'] = round(time.monotonic() - start, 1)
    return out


@dataclass(frozen=True)
class Klass:
    """One class τ_{ℓ,p} seen through its shadow: E(F_q) labelled by φ_q at each of its primes."""

    d: int
    ell: int
    fibres: tuple[Fibre, ...]
    p: int

    @property
    def nonzero(self) -> bool:
        """Whether the derived point is not p-divisible at some q: the class is not zero."""
        return any(f.target for f in self.fibres)


def klasses(e: Gen, results: Sequence[tuple[int, int, dict[str, Any]]]) -> list[Klass]:
    """Every class of one curve from its cached shadows, (D, ℓ, result) each."""
    return [
        Klass(
            d=d,
            ell=ell,
            fibres=tuple(
                sieve.fibre(e, q, int(p), None if w is None else (w[0], w[1]))
                for q, w in zip(r['primes'], r['images'], strict=True)
            ),
            p=int(p),
        )
        for d, ell, res in results
        for p, r in res['p'].items()
    ]


def chosen(ks: Sequence[Klass]) -> list[Klass]:
    """One nonzero class per p, the one of least ℓ: a point in all their cosets at once exists, by CRT."""
    out: dict[int, Klass] = {}
    for k in sorted((k for k in ks if k.nonzero), key=lambda k: (k.ell, -k.d)):
        out.setdefault(k.p, k)
    return [out[p] for p in sorted(out)]


def masks(ks: Sequence[Klass], mode: str) -> list[tuple[int, Mask]]:
    """The classes' conditions in `mode`, merged per prime q."""
    out: dict[int, Mask] = {}
    for k in ks:
        for f in k.fibres:
            out[f.q] = out[f.q] & f.allowed(mode) if f.q in out else f.allowed(mode)
    return sorted(out.items(), key=lambda t: t[0])


def naive(x: Fraction) -> int:
    """max(|a|, s²) for x = a/s²."""
    return max(abs(x.numerator), x.denominator)


def gp(point: Point) -> Gen:
    """A rational point as PARI's [x, y]."""
    return pari([pari(str(point[0])), pari(str(point[1]))])


def rebuild(e: Gen, points: Sequence[Point]) -> dict[str, Any]:
    """A basis of E(Q) from found points and the regulator BSD predicts, |Sha| = 1 assumed.

    The two least points by naive height that are independent; their index in E(Q) is √(det of their height
    matrix / regulator); saturation at the primes dividing it closes the gap.
    """
    regulator = pari.lfun(e, 1, 2) / 2 / pari.ellbsd(e)
    ordered = sorted(points, key=lambda pt: naive(pt[0]))
    first = gp(ordered[0])
    second = next(
        gp(pt) for pt in ordered[1:] if abs(pari.matdet(pari.ellheightmatrix(e, [first, gp(pt)]))) > INDEPENDENT
    )
    ratio = float(pari.matdet(pari.ellheightmatrix(e, [first, second])) / regulator)
    index = round(math.sqrt(ratio))
    bound = max([int(r) for r in pari.factor(index)[0]] + [1]) + 1
    basis = pari.ellsaturation(e, [first, second], bound)
    return {
        'basis': [[str(c) for c in b] for b in basis],
        'heights': [float(pari.ellheight(e, b)) for b in basis],
        'hermite': 2 / math.sqrt(3) * math.sqrt(float(regulator)),  # the least ĥ on a lattice of this covolume
        'index': index,
        'index_squared': ratio,
        'pair': [[str(c) for c in first], [str(c) for c in second]],
        'regulator': float(regulator),
        'saturated_ratio': float(pari.matdet(pari.ellheightmatrix(e, basis)) / regulator),
    }


def kept(a: Ainvs, ks: Sequence[Klass], mode: str, h: int) -> list[Point]:
    """The points of naive height < h on any one of the classes' cosets or lines, each class searched alone."""
    out = {pt[0]: pt for k in ks for pt in sieve.search(a, masks([k], mode), h).points}
    return [out[x] for x in sorted(out, key=naive)]


def ladder(label: str, e: Gen, ks: Sequence[Klass], hs: Sequence[int]) -> list[str]:
    """Per height: the blind grid, then how many abscissas each sieve keeps, and how many rational points exist.

    The sieves: the standard one at the classes' primes, any one class's line, any one class's coset, and every
    class's coset at once.
    """
    a = cast('Ainvs', tuple(int(c) for c in e[:5]))
    rows = []
    for h in hs:
        std = sieve.search(a, [(q, sieve.abscissas(a, q)) for q, _ in masks(ks, 'line')], h)
        joint = sieve.search(a, masks(ks, 'coset'), h)
        n = len({str(pt[0]) for pt in pari.ellratpoints(e, h)})
        counts = (len(std.points), len(kept(a, ks, 'line', h)), len(kept(a, ks, 'coset', h)), len(joint.points), n)
        rows.append('\t'.join(map(str, (label, h, sieve.grid(h), *counts))))
    return rows


def judge(e: Gen, gens: Sequence[Point], ks: Sequence[Klass], built: dict[str, Any]) -> dict[str, Any]:
    """Against Cremona's generators: the lattices' ratio, and where each generator falls under each class."""
    cremona = [gp(g) for g in gens]
    basis = [pari([pari(c) for c in b]) for b in built['basis']]
    combos = {'P': (1, 0), 'Q': (0, 1), 'P+Q': (1, 1), 'P-Q': (1, -1)}
    where = {}
    for name, (i, j) in combos.items():
        pt = pari.elladd(e, pari.ellmul(e, cremona[0], i), pari.ellmul(e, cremona[1], j))
        point = (Fraction(str(pt[0])), Fraction(str(pt[1])))
        where[name] = {f'{k.d} {k.ell} {k.p}': sieve.scalar(k.fibres, point) for k in ks if k.nonzero}
    return {
        'cremona_over_basis': float(
            pari.matdet(pari.ellheightmatrix(e, cremona)) / pari.matdet(pari.ellheightmatrix(e, basis))
        ),
        'scalars': where,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Compute the shadows, then run the ladder and the rebuild per curve."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--curves', default=','.join(f'{c}:{b}' for c, b in run.CURVES))
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--discriminants', type=int, default=4)
    parser.add_argument('--ladder', type=int, default=LADDER)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    lines = {parse(line).label: line for line in args.data.read_text().splitlines()}
    args.cache.mkdir(parents=True, exist_ok=True)
    jobs = run.cases(lines, args.curves, args.discriminants, args.cache)
    with ProcessPoolExecutor(args.workers) as pool:
        done = list(pool.map(run.cached, *zip(*jobs, strict=True), [compute] * len(jobs)))
    results = {job[0]: res for job, res in zip(jobs, done, strict=True)}
    shadows, rows = [SHADOW_HEADER], [LADDER_HEADER]
    report: dict[str, Any] = {}
    marks: dict[str, None] = {'curve\tnaive': None}  # each generator's naive height, once, in order: judging only
    for (_, line, d, ell, _), res in zip(jobs, done, strict=True):
        for p, r in res['p'].items():
            for q, w in zip(r['primes'], r['images'], strict=True):
                shadows.append(
                    f'{parse(line).label}\t{d}\t{ell}\t{p}\t{q}\t' + ('∞\t∞' if w is None else f'{w[0]}\t{w[1]}')
                )
    for spec in args.curves.split(','):
        label = spec.split(':')[0]
        curve = parse(lines[label])
        e = pari.ellinit(list(curve.ainvs))
        ks = klasses(e, [(j[2], j[3], results[j[0]]) for j in run.cases(lines, spec, args.discriminants, args.cache)])
        best = chosen(ks)
        if not best:  # no nonzero class within the bound (446d1): nothing to sieve with
            continue
        marks |= {f'{label}\t{naive(g[0])}': None for g in curve.gens}
        rows += ladder(label, e, best, list(sieve.ladder(10, args.ladder)))
        found = kept(curve.ainvs, best, 'line', args.ladder)
        built = rebuild(e, found)
        report[label] = {
            'classes': len(ks),
            'conditions': [f'{k.d} {k.ell} {k.p}' for k in best],
            'nonzero': sum(k.nonzero for k in ks),
            'survivors': len(found),
            **built,
            **judge(e, curve.gens, ks, built),
        }
    (args.out / 'shadows.tsv').write_text('\n'.join(shadows) + '\n')
    (args.out / 'generators.tsv').write_text('\n'.join(marks) + '\n')
    (args.out / 'ladder.tsv').write_text('\n'.join(rows) + '\n')
    (args.out / 'rebuild.json').write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
