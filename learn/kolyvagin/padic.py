"""The p-adic size: what the p-adic L-function's leading term adds to the real regulator at rank 2.

At a good ordinary prime p the p-adic BSD conjecture (Mazur–Tate–Teitelbaum) makes the order-2 leading term of
L_p(E), over (1 − 1/α)² and the same Tamagawa and torsion terms, the p-adic regulator R_p times |Sha|: the
determinant of the cyclotomic p-adic height pairing on a basis of E(Q). PARI's `ellpadicbsd` returns that number
from modular symbols alone, no point used. Like R it is a determinant, the same for every basis, so it can only
do what R does: tell a pair of points its index in E(Q). `python -m kolyvagin.padic --data <allgens…> --out <dir>`
shows it on pairs m·P₁ + n·P₂ of the basis `size.manin` finds: the three entries of the height matrix change
with the basis, the determinant does not, and det/R_p is the index squared at every p, as det/R is.
"""

import argparse
import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from kolyvagin import size
from kolyvagin.heegner import Gen, pari
from learn.cremona import parse

CURVES = ('389a1', '433a1', '563a1', '571b1')
DIGITS = 6
MATCH = 2  # p-adic digits two numbers must share to count as equal
# pairs of E(Q) as integer matrices on a basis: four bases, the three sublattices of index 2, one of 3, 4 and 5
PAIRS = (
    ((1, 0), (0, 1)),
    ((1, 1), (0, 1)),
    ((2, 1), (1, 1)),
    ((1, -1), (1, 0)),
    ((2, 0), (0, 1)),
    ((1, 0), (0, 2)),
    ((1, 1), (1, -1)),
    ((3, 0), (0, 1)),
    ((2, 0), (0, 2)),
    ((2, 1), (-1, 2)),
)
PRIMES = 4

GRAM = pari(
    """(E, p, n, P, Q) -> my(s = [1, -ellpadics2(E, p, n)]~, h = (A, B) -> ellpadicheight(E, p, n, A, B) * s);
    [h(P, P), h(P, Q), h(Q, Q)]""",
)


def ordinary(e: Gen, count: int) -> list[int]:
    """The first `count` primes p ≥ 5 of good ordinary reduction: p divides neither the conductor nor a_p."""
    out: list[int] = []
    p = 3
    while len(out) < count:
        p = int(pari.nextprime(p + 1))
        if int(pari.ellglobalred(e)[0]) % p and int(pari.ellap(e, p)) % p:
            out.append(p)
    return out


def predicted(e: Gen, p: int, digits: int) -> tuple[int, Gen]:
    """The order of vanishing of L_p(E) and R_p·|Sha| as p-adic BSD predicts it, from the L-side alone."""
    order, leading = pari.ellpadicbsd(e, p, digits)
    return int(order), leading


def combine(e: Gen, basis: Sequence[Gen], row: tuple[int, int]) -> Gen:
    """row[0]·basis[0] + row[1]·basis[1]."""
    return pari.elladd(e, pari.ellmul(e, basis[0], row[0]), pari.ellmul(e, basis[1], row[1]))


def agreement(value: Gen, target: int, p: int) -> int:
    """How many p-adic digits of `value` agree with the integer `target`."""
    return int(pari.valuation(value - target, p))


def pairs(e: Gen, basis: Sequence[Gen], regulator: float, leading: dict[int, Gen], digits: int) -> list[dict[str, Any]]:
    """Each pair of `PAIRS`: the real determinant over R, and at each p the height matrix and its determinant's fit."""
    out = []
    for rows in PAIRS:
        pts = [combine(e, basis, r) for r in rows]
        index2 = round(size.det(e, pts) / regulator)
        at = {}
        for p, lp in leading.items():
            a, b, c = GRAM(e, p, digits, *pts)
            at[str(p)] = {'agrees': agreement((a * c - b * b) / lp, index2, p), 'matrix': [str(a), str(b), str(c)]}
        out.append({'index_squared': index2, 'p': at, 'pair': [list(r) for r in rows]})
    return out


def separated(table: Sequence[dict[str, Any]]) -> int:
    """How many two of the pairs some p tells apart that the real regulator does not.

    Two pairs of one real index are told apart at p unless both determinants are that index squared times R_p to
    `MATCH` digits.
    """
    return sum(
        s['index_squared'] == t['index_squared']
        and any(min(s['p'][p]['agrees'], t['p'][p]['agrees']) < MATCH for p in s['p'])
        for i, s in enumerate(table)
        for t in table[:i]
    )


def curve(e: Gen, count: int, digits: int) -> dict[str, Any]:
    """One curve: R_p from the L-side at `count` primes, then the pairs."""
    r = size.regulator(e)
    basis = size.manin(e, size.cps(e), r).basis
    found = {p: predicted(e, p, digits) for p in ordinary(e, count)}
    table = pairs(e, basis, r, {p: lp for p, (_, lp) in found.items()}, digits)
    return {
        'basis': [[str(c) for c in pt] for pt in basis],
        'pairs': table,
        'primes': {str(p): {'leading': str(lp), 'order': order} for p, (order, lp) in found.items()},
        'regulator': r,
        'separated': separated(table),
    }


def main(argv: Sequence[str] | None = None) -> None:
    """Run every curve and write padic.json."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--curves', default=','.join(CURVES))
    parser.add_argument('--data', type=Path, nargs='+', required=True)
    parser.add_argument('--digits', type=int, default=DIGITS)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--primes', type=int, default=PRIMES)
    args = parser.parse_args(argv)
    lines = {parse(line).label: line for path in args.data for line in path.read_text().splitlines()}
    out = {
        label: curve(pari.ellinit(list(parse(lines[label]).ainvs)), args.primes, args.digits)
        for label in args.curves.split(',')
    }
    (args.out / 'padic.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
