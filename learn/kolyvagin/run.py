"""Kolyvagin's classes on rank-2 curves: which line each picks, against the line the localisation predicts.

`python -m kolyvagin.run --data <an allgens file> --out <dir> --cache <dir>` writes `classes.tsv` (classes
computed here from Heegner points) and `stein.tsv` (Stein's published classes, each with the prediction). Each
(curve, D, ℓ) is cached as JSON once computed, so a stopped run resumes.
"""

import argparse
import json
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import cache
from itertools import islice
from pathlib import Path
from typing import Any

from kolyvagin import fp, heegner, stein
from kolyvagin.heegner import Gen, pari
from learn.cremona import parse

DIGITS = 40  # the first precision tried; heegner.field raises it until K_ℓ is recognised
PRIMES = (2, 3, 5, 7)
ROWS = 30

# (curve, ℓ bound): 389a1 as far as one case finishes inside a 30-minute slot, the others to the first few primes
CURVES = (('389a1', 44), ('433a1', 30), ('446d1', 30), ('563a1', 30), ('571b1', 30))
HEADER = (
    'curve\td\tell\tp\tclass\tfound\tkernel\ttwist_dies\tpredicted\tmatch\tprimes\tdigits\tdegree\tseconds\ttwist_sha'
)
STEIN_HEADER = 'curve\td\tq\ttable\tell\tc\tpublished\tkernel\ttwist_dies\tpredicted\tmatch'


@dataclass(frozen=True)
class Context:
    """A curve over K = Q(√D): E, its generators P and Q, E^D's minimal model and generator R."""

    basis: tuple[Gen, Gen]
    e: Gen
    r: Gen
    twist: Gen
    twist_rank: int


def show(v: Sequence[int] | None, absent: str = '0') -> str:
    """A line as a:b, or `absent`: 0 for a zero class, `none` for a kernel that is not a line."""
    return absent if v is None else ':'.join(map(str, v))


def heegner_discriminants(line: str, count: int) -> list[int]:
    """The first discriminants D of class number one and units ±1 for which E(K) has rank 3.

    Every prime of the conductor splits in K (the Heegner hypothesis), and E^D has analytic rank 1.
    """
    n = parse(line).conductor
    found = (
        d
        for d in (-7, -8, -11, -19, -43, -67, -163)
        if all(int(pari.kronecker(d, f)) == 1 for f in pari.factor(n)[0]) and context(line, d).twist_rank == 1
    )
    return list(islice(found, count))


@cache
def context(line: str, d: int) -> Context:
    """The curve's arithmetic over Q(√d), computed once."""
    curve = parse(line)
    e = pari.ellinit(list(curve.ainvs))
    basis = tuple(pari([pari(c.numerator) / c.denominator for c in g]) for g in curve.gens)
    twist, r, rank = heegner.twist_generator(e, d)
    return Context(basis=(basis[0], basis[1]), e=e, r=r, twist=twist, twist_rank=rank)


def prediction(ctx: Context, p: int, ell: int) -> tuple[fp.Vector | None, bool, fp.Vector | None]:
    """The kernel's line on E(Q)/p at ℓ, whether R dies at ℓ, and the predicted line (None: the class is 0)."""
    kernel = fp.line(heegner.local_kernel(ctx.e, ctx.basis, p, ell), p)
    dies = heegner.twist_divisible(ctx.twist, ctx.r, p, ell)
    return kernel, dies, None if dies else kernel


def kolyvagin_primes(e: Gen, d: int, p: int, bound: int, bad: int) -> list[int]:
    """The primes ℓ ≤ bound, ℓ ∤ bad·p, inert in Q(√d) with p | a_ℓ and p | ℓ + 1."""
    return [
        ell
        for ell in map(int, pari.primes([3, bound]))
        if bad * p % ell and int(pari.kronecker(d, ell)) == -1 and (ell + 1) % p == 0 == int(pari.ellap(e, ell)) % p
    ]


def compute(line: str, d: int, ell: int, ps: Sequence[int]) -> dict[str, Any]:
    """Every p's class at one (curve, D, ℓ): K_ℓ found once, then the derived class and the prediction per p."""
    start = time.monotonic()
    ctx = context(line, d)
    field = heegner.field(ctx.e, parse(line).conductor, d, ell, DIGITS)
    out: dict[str, Any] = {'degree': int(pari.poldegree(field.z)), 'digits': field.digits, 'p': {}}
    for p in ps:
        derived = heegner.derived(field, ctx.basis, p, ROWS)
        kernel, dies, predicted = prediction(ctx, p, ell)
        out['p'][str(p)] = {
            'kernel': kernel,
            'primes': len(derived.primes),
            'predicted': predicted,
            'solutions': derived.solutions,
            'traces_vanish': derived.traces_vanish,
            'twist_dies': dies,
        }
    out['seconds'] = round(time.monotonic() - start, 1)
    return out


type Compute = Callable[[str, int, int, Sequence[int]], dict[str, Any]]


def cached(  # noqa: PLR0913, PLR0917 — the case's four coordinates and what computes it, positional for pool.map (2026-12-08)
    path: Path, line: str, d: int, ell: int, ps: Sequence[int], fn: Compute = compute
) -> dict[str, Any]:
    """`fn`, read from `path` when an earlier run wrote it; written whole or not at all, so a kill is safe."""
    if not path.exists():
        part = path.with_suffix('.part')
        part.write_text(json.dumps(fn(line, d, ell, ps)))
        part.replace(path)
    result: dict[str, Any] = json.loads(path.read_text())
    return result


def rows(line: str, d: int, ell: int, result: dict[str, Any]) -> list[str]:
    """One TSV row per p: the class found, the kernel, whether R dies, the prediction and whether they agree.

    Then the run's precision and cost, and |Sha(E^D)| as BSD predicts it (the prediction assumes Sha(E/K)[p] = 0).
    """
    curve = parse(line)
    ctx = context(line, d)
    sha = heegner.twist_sha(ctx.twist, ctx.r)
    out = []
    for p, r in result['p'].items():
        found = [tuple(s) for s in r['solutions']]
        spans = fp.normalise(found[0], int(p)) if len(found) == 1 else None
        klass = show(found[0]) if len(found) == 1 else f'{len(found)} solutions'
        predicted = None if r['predicted'] is None else tuple(r['predicted'])
        match = len(found) == 1 and r['traces_vanish'] and spans == predicted
        kernel = show(r['kernel'], 'none')
        out.append(
            '\t'.join(
                map(
                    str,
                    (
                        curve.label,
                        d,
                        ell,
                        p,
                        klass,
                        show(spans) if len(found) == 1 else '?',
                        kernel,
                        int(r['twist_dies']),
                        show(predicted),
                        int(match),
                        r['primes'],
                        result['digits'],
                        result['degree'],
                        result['seconds'],
                        sha,
                    ),
                ),
            ),
        )
    return out


def stein_rows(lines: dict[str, str], curves: set[str]) -> list[str]:
    """Stein's Tables 8.2–8.4 entry by entry, for the curves named, beside the prediction; `match` as stein.py says."""
    out = []
    for block in (b for b in stein.TABLE_8_3 if b.curve in curves):
        ctx = context(lines[block.curve], block.d)
        for published, cs in block.lines.items():
            for c in cs:
                kernel, dies, predicted = prediction(ctx, block.q, c)
                match = (predicted is None) == (published == (0, 0))
                out.append(
                    f'{block.curve}\t{block.d}\t{block.q}\t8.3\t{block.ells[0]},{block.ells[1]}\t{c}\t'
                    f'{show(published) if published != (0, 0) else 0}\t{show(kernel, "none")}\t'
                    f'{int(dies)}\t{show(predicted)}\t{int(match)}',
                )
    for row in (r for r in stein.TABLE_8_2 if r.curve in curves):
        ctx = context(lines[row.curve], row.d)
        at_ell = prediction(ctx, row.q, row.ell)[0]
        for c, printed in [(c, False) for c in row.zero] + [(c, True) for c in row.nonzero]:
            kernel, dies, predicted = prediction(ctx, row.q, c)
            nonzero = predicted is not None and predicted != at_ell
            out.append(
                f'{row.curve}\t{row.d}\t{row.q}\t8.2\t{row.ell}\t{c}\t{"z≠0" if printed else "z=0"}\t'
                f'{show(kernel, "none")}\t{int(dies)}\t{show(predicted)}\t{int(nonzero == printed)}',
            )
    return out


def consistent(rows_: Sequence[str]) -> dict[str, bool]:
    """Per Table 8.3 block: each printed line maps to one predicted line and no two printed lines to the same."""
    seen: dict[str, dict[str, set[str]]] = {}
    for r in rows_:
        curve, d, q, table, ells, _, published, _, _, predicted, _ = r.split('\t')
        if table == '8.3' and published != '0':
            seen.setdefault(f'{curve} {d} {q} {ells}', {}).setdefault(published, set()).add(predicted)
    return {
        k: all(len(v) == 1 for v in m.values()) and len({next(iter(v)) for v in m.values()}) == len(m)
        for k, m in seen.items()
    }


type Job = tuple[Path, str, int, int, list[int]]


def cases(lines: dict[str, str], curves: str, count: int, cache: Path) -> list[Job]:
    """Every (curve, D, ℓ) for `curves` as label:bound,…, with its cache path and its primes p; small ℓ first.

    Small ℓ first, so a slot that ends early has finished the most cases.
    """
    jobs = []
    for spec in curves.split(','):
        label, bound = spec.split(':')
        curve = parse(lines[label])
        bad = int(pari.ellglobalred(pari.ellinit(list(curve.ainvs)))[0])
        for d in heegner_discriminants(lines[label], count):
            e = context(lines[label], d).e
            ells = sorted({ell for p in PRIMES for ell in kolyvagin_primes(e, d, p, int(bound), bad * -d)})
            for ell in ells:
                ps = [p for p in PRIMES if ell in kolyvagin_primes(e, d, p, int(bound), bad * -d)]
                jobs.append((cache / f'{label}_{-d}_{ell}.json', lines[label], d, ell, ps))
    return sorted(jobs, key=lambda job: job[3])


def main(argv: Sequence[str] | None = None) -> None:
    """Run the experiment and write classes.tsv, stein.tsv and summary.json."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--curves', default=','.join(f'{c}:{b}' for c, b in CURVES))
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--discriminants', type=int, default=4)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--stein', default=','.join(sorted({r.curve for r in stein.TABLE_8_2})))
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    lines = {parse(line).label: line for line in args.data.read_text().splitlines()}
    args.cache.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    jobs = cases(lines, args.curves, args.discriminants, args.cache)
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(cached, *zip(*jobs, strict=True)))
    table = [HEADER] + [r for job, res in zip(jobs, results, strict=True) for r in rows(job[1], job[2], job[3], res)]
    (args.out / 'classes.tsv').write_text('\n'.join(table) + '\n')
    summary: dict[str, Any] = {
        'classes': len(table) - 1,
        'classes_matching': sum(r.split('\t')[9] == '1' for r in table[1:]),
    }
    if args.stein:
        srows = stein_rows(lines, set(args.stein.split(',')))
        (args.out / 'stein.tsv').write_text('\n'.join([STEIN_HEADER, *srows]) + '\n')
        summary |= {
            'stein_entries': len(srows),
            'stein_matching': sum(r.endswith('\t1') for r in srows),
            'stein_lines_consistent': consistent(srows),
        }
    (args.out / 'summary.json').write_text(json.dumps(summary, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
