"""The shadow turning: on 389a1, the line in E(Q)/p each Kolyvagin prime ℓ predicts, far past the computed classes.

The line is the kernel of E(Q)/p → E(F_ℓ²)/p, exact and cheap, so it runs to ℓ < 2000 for p = 3 and 5 where the
derived classes themselves stop at ℓ ≤ 43. `python -m kolyvagin.shadow --data <an allgens file> --out <dir>` writes
`shadow.tsv`: p, ℓ, the kernel's line (`all` or `zero` when the kernel is not a line) and the discriminants D of
`run`'s fields in which ℓ is a Kolyvagin prime, inert with p | a_ℓ and p | ℓ + 1.
"""

import argparse
from collections.abc import Sequence
from pathlib import Path

from kolyvagin import fp, heegner, run
from kolyvagin.heegner import pari
from learn.cremona import parse

BOUND = 2000
CURVE = '389a1'
HEADER = 'p\tell\tkernel\tinert'
PS = (3, 5)


def rows(line: str, ds: Sequence[int], ps: Sequence[int], bound: int) -> list[str]:
    """One row per p and ℓ < bound that is a Kolyvagin prime in some Q(√D), D in `ds`: the kernel's line there."""
    ctx = run.context(line, ds[0])  # E and its generators; the kernel on E(Q)/p does not depend on D
    bad = int(pari.ellglobalred(ctx.e)[0])
    out = []
    for p in ps:
        inert: dict[int, list[int]] = {}
        for d in ds:
            for ell in run.kolyvagin_primes(ctx.e, d, p, bound - 1, bad * -d):
                inert.setdefault(ell, []).append(d)
        for ell, fields in sorted(inert.items()):
            vectors = heegner.local_kernel(ctx.e, ctx.basis, p, ell)
            kernel = run.show(fp.line(vectors, p), 'all' if len(vectors) == p * p else 'zero')
            out.append(f'{p}\t{ell}\t{kernel}\t{",".join(map(str, fields))}')
    return out


def main(argv: Sequence[str] | None = None) -> None:
    """Write shadow.tsv for 389a1 over `run`'s first four discriminants."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound', type=int, default=BOUND)
    parser.add_argument('--data', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    line = next(line for line in args.data.read_text().splitlines() if parse(line).label == CURVE)
    table = [HEADER, *rows(line, run.heegner_discriminants(line, 4), PS, args.bound)]
    (args.out / 'shadow.tsv').write_text('\n'.join(table) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
