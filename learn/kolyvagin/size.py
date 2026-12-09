"""Give the shadows a size: Manin's conditional algorithm from L-data to generators, run with the generators hidden.

A shadow fixes a line in E(Q)/p and no height. The size comes from the other side of the BSD formula: with the
rank equal to the order of the zero and the formula true, L″(1)/2 over the period, the Tamagawa numbers and the
torsion term is R·|Sha| ≥ R, the determinant of the canonical height on E(Q) modulo torsion. A lattice of rank 2
and determinant at most that has a nonzero vector with ĥ ≤ (2/√3)·√R (Hermite), and beside its least vector P₁ a
second basis vector with ĥ ≤ R/ĥ(P₁) + ĥ(P₁)/4 (a reduced basis). Every rational point has naive height
h(x) ≤ ĥ + B for an explicit B (Cremona–Prickett–Siksek), so both are found by listing every rational point of
naive height ≤ exp(bound + B): the least point of the first list is the least of E(Q), and the least point of the
second list independent of it completes a basis. Nothing is assumed about Sha beyond the formula: the basis'
determinant against L″(1)/2 over the other terms reads |Sha| off.

`python -m kolyvagin.size --data <allgens…> --out <dir>` runs it on `CURVES`, sets the shadows of `shadows.tsv`
beside it where there are any, and writes `size.json` and the lattice as found, `size.tsv`. Cremona's generators
are read only to judge.
"""

import argparse
import json
import math
import time
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, cast

from kolyvagin import rebuild, sieve
from kolyvagin.heegner import Gen, pari
from kolyvagin.rebuild import INDEPENDENT, Klass, gp, naive
from learn.cremona import parse

CURVES = ('389a1', '433a1', '563a1', '571b1', '27971a1', '71289b1')
HEADER = 'curve\tm\tn\theight\tnaive\tlines'
HERMITE = 2 / math.sqrt(3)  # γ₂: a rank-2 lattice of determinant R has a nonzero vector of norm ≤ γ₂·√R
SLACK = 1 + 1e-9  # the bounds are floating point: widen each by a part in 10⁹
WINDOW = 8  # the lattice is written out to this multiple of the second bound, for the figure
STAR = {-4: Fraction(4, 3), -3: Fraction(3, 2), -1: Fraction(1), 3: Fraction(1, 2), 4: Fraction(2, 3)}

DOUBLING = pari(
    """(E) -> my(x = 'x, f = 4*x^3 + E.b2*x^2 + 2*E.b4*x + E.b6, g = x^4 - E.b4*x^2 - 2*E.b6*x - E.b8);
    [[f, g], [x^4*subst(f, x, 1/x), x^4*subst(g, x, 1/x)]]""",
)
INVARIANTS = pari('(E) -> [E.b2, E.disc, E.j]')
LOCAL = pari('(E) -> [[p, elllocalred(E, p)[2], elllocalred(E, p)[4]] | p <- factor(ellglobalred(E)[1])[, 1]]')
VALUES = pari(
    """(P, Q) -> my(at = (T, r) -> abs(subst(T, 'x, r)), v = [at(Q, r) | r <- Vec(polrootsreal(P, [-1, 1]))], S);
    S = concat([[-1, 1], concat([Vec(polrootsreal(T, [-1, 1])) | T <- [Q, P', Q', P + Q, P - Q], poldegree(T) > 0])]);
    concat(v, [max(at(P, r), at(Q, r)) | r <- S, subst(P, 'x, r) >= 0])""",
)


def regulator(e: Gen) -> float:
    """R·|Sha| as BSD predicts it at analytic rank 2: L″(1)/2 over the period, Tamagawa numbers and torsion term."""
    return float(pari.lfun(e, 1, 2) / 2 / pari.ellbsd(e))


def alpha(kodaira: int, c: int) -> Fraction:
    """α_p of Cremona–Prickett–Siksek's Table 1, by PARI's Kodaira code and the Tamagawa number."""
    if c == 1:
        return Fraction(0)
    if kodaira > 4:  # noqa: PLR2004 — PARI's code for I_m is 4 + m
        m = kodaira - 4
        return Fraction(m, 4) if m % 2 == 0 else Fraction(m * m - 1, 4 * m)
    if kodaira < -4:  # noqa: PLR2004 — and −4 − m for I_m*
        return Fraction(1) if c == 2 else Fraction(-kodaira, 4)  # noqa: PLR2004 — c is 2 or 4 there
    return STAR[kodaira]


def cps(e: Gen) -> float:
    """B with h(x(P)) ≤ ĥ(P) + B on E(Q), E minimal: Cremona–Prickett–Siksek 2006, Theorem 1 over Q.

    B = (1/3)·log ε_∞ + Σ α_p·log p. At the real place ε_∞⁻¹ = min(e, e′), the infima of max(|f|, |g|) on
    {x ∈ [−1, 1]: f ≥ 0} and of max(|F|, |G|) on {x ∈ [−1, 1]: F ≥ 0}, x(2P) = g/f and F, G the same in 1/x
    (Lemma 9), each attained at an end point, a root of f, g, f′, g′ or f ± g (Lemma 10). A root of f bounds the
    set, so it is tested by |g| alone, as eclib does, and rounding cannot drop it.
    """
    (f, g), (ff, gg) = DOUBLING(e)
    least = min(float(v) for v in [*VALUES(f, g), *VALUES(ff, gg)])
    return -math.log(least) / 3 + sum(float(alpha(int(k), int(c))) * math.log(int(p)) for p, k, c in LOCAL(e))


def silverman(e: Gen) -> float:
    """The same B by Silverman 1990, Theorem 1.1, as eclib and Sage state it, with his constant 0.973."""
    b2, disc, j = INVARIANTS(e)
    big = math.log(max(abs(int(pari.numerator(j))), int(pari.denominator(j))))
    return (
        2 * 0.973
        + big / 12
        + math.log(abs(int(disc))) / 6
        + math.log(max(abs(float(j)), 1)) / 6
        + math.log(max(abs(int(b2)) / 12, 1))
        + (math.log(2) if b2 else 0)
    )


def det(e: Gen, points: Sequence[Gen]) -> float:
    """The determinant of the canonical height pairing on `points`."""
    return float(pari.matdet(pari.ellheightmatrix(e, points)))


@dataclass(frozen=True)
class Stage:
    """One enumeration: every rational point of naive height ≤ `height`, and those among them with ĥ ≤ `bound`."""

    bound: float
    height: int
    points: tuple[Gen, ...]
    seconds: float
    within: tuple[tuple[float, Gen], ...]

    def summary(self) -> dict[str, Any]:
        """The numbers the report keeps."""
        return {
            'blind': sieve.grid(self.height),
            'bound': self.bound,
            'candidates': len(self.within),
            'height': self.height,
            'points': len(self.points),
            'seconds': round(self.seconds, 2),
        }


def reach(e: Gen, bound: float, b: float) -> Stage:
    """Every point of infinite order with ĥ ≤ bound, one per abscissa, least first: each has h(x) ≤ bound + b."""
    start = time.monotonic()
    height = math.floor(math.exp(bound + b)) + 1
    seen = {str(pt[0]): pt for pt in pari.ellratpoints(e, height)}
    free = [pt for pt in seen.values() if int(pari.ellorder(e, pt)) == 0]
    rated = sorted(((float(pari.ellheight(e, pt)), pt) for pt in free), key=lambda t: t[0])
    return Stage(
        bound=bound,
        height=height,
        points=tuple(free),
        seconds=time.monotonic() - start,
        within=tuple(t for t in rated if t[0] <= bound),
    )


@dataclass(frozen=True)
class Built:
    """What the algorithm returns: the two enumerations and the basis, least vector first."""

    basis: tuple[Gen, Gen]
    first: Stage
    regulator: float
    second: Stage


def manin(e: Gen, b: float, r: float) -> Built:
    """A basis of E(Q) modulo torsion from r ≥ its regulator and b ≥ h(x) − ĥ, rank 2 assumed."""
    first = reach(e, HERMITE * math.sqrt(r) * SLACK, b)
    if not first.within:
        msg = 'no point under the Hermite bound: r is below the regulator, or the rank is not 2'
        raise ValueError(msg)
    least, p1 = first.within[0]
    second = reach(e, (r / least + least / 4) * SLACK, b)
    p2 = next(pt for _, pt in second.within if abs(det(e, [p1, pt])) > INDEPENDENT)
    return Built(basis=(p1, p2), first=first, regulator=r, second=second)


def coordinates(e: Gen, basis: Sequence[Gen], point: Gen) -> tuple[float, float]:
    """(m, n) with point = m·basis[0] + n·basis[1] in E(Q) ⊗ R, by the height pairing."""
    a, b, c = (float(pari.ellheight(e, basis[i], basis[j])) for i, j in ((0, 0), (0, 1), (1, 1)))
    u, v = (float(pari.ellheight(e, point, basis[i])) for i in (0, 1))
    return (c * u - b * v) / (a * c - b * b), (a * v - b * u) / (a * c - b * b)


def shadows(path: Path, label: str) -> list[tuple[int, int, dict[str, Any]]]:
    """One curve's rows of `shadows.tsv` as `rebuild.klasses` reads them: (D, ℓ, the images per p)."""
    out: dict[tuple[int, int], dict[str, Any]] = {}
    for row in path.read_text().splitlines()[1:]:
        curve, d, ell, p, q, x, y = row.split('\t')
        if curve == label:
            at = out.setdefault((int(d), int(ell)), {'p': {}})['p'].setdefault(p, {'images': [], 'primes': []})
            at['primes'].append(int(q))
            at['images'].append(None if x == '∞' else (int(x), int(y)))
    return [(d, ell, res) for (d, ell), res in out.items()]


def pruned(e: Gen, ks: Sequence[Klass], built: Built) -> dict[str, Any]:
    """What the chosen classes' lines keep of the second enumeration, and the work each sieve does to that height.

    Work is the candidates a Chinese-remainder search builds: the standard sieve at the shadows' primes against
    each class's line searched alone.
    """
    a = cast('sieve.Ainvs', tuple(int(c) for c in e[:5]))
    h = built.second.height
    standard = sieve.search(a, [(q, sieve.abscissas(a, q)) for q, _ in rebuild.masks(ks, 'line')], h)
    lines = [sieve.search(a, rebuild.masks([k], 'line'), h) for k in ks]
    on = {str(pt[0]) for found in lines for pt in found.points}
    kept = [pt for _, pt in built.second.within if str(pt[0]) in on]
    return {
        'basis_on_lines': any(
            abs(det(e, [s, t]) / built.regulator - 1) < INDEPENDENT for i, s in enumerate(kept) for t in kept[:i]
        ),
        'candidates_on_lines': len(kept),
        'conditions': [f'{k.d} {k.ell} {k.p}' for k in ks],
        'points_on_lines': len(on),
        'work_lines': sum(found.generated for found in lines),
        'work_standard': standard.generated,
    }


def report(e: Gen, built: Built, gens: Sequence[Gen]) -> dict[str, Any]:
    """The run in numbers, and Cremona's generators in the basis found: integers of determinant ±1 when it is his."""
    p1, p2 = built.basis
    theirs = [[round(c) for c in coordinates(e, built.basis, g)] for g in gens]
    return {
        'basis': [[str(c) for c in pt] for pt in built.basis],
        'cps': cps(e),
        'cremona_in_basis': theirs,
        'first': built.first.summary(),
        'gram': [float(pari.ellheight(e, p1)), float(pari.ellheight(e, p1, p2)), float(pari.ellheight(e, p2))],
        'hermite': built.first.bound,
        'naive': [naive(Fraction(str(pt[0]))) for pt in built.basis],
        'product_bound': 4 * built.regulator / 3 / float(pari.ellheight(e, p1)),
        'regulator': built.regulator,
        'same_lattice': abs(theirs[0][0] * theirs[1][1] - theirs[0][1] * theirs[1][0]) == 1,
        'saturated': str(pari.ellsaturation(e, list(built.basis), 100)) == str(pari(list(built.basis))),
        'second': built.second.summary(),
        'sha': built.regulator / det(e, built.basis),
        'silverman': silverman(e),
    }


def lattice(label: str, e: Gen, built: Built, ks: Sequence[Klass]) -> list[str]:
    """E(Q) around the origin in the basis found, one of ±: m·P₁ + n·P₂ with ĥ ≤ WINDOW × the second bound.

    Each with its ĥ, its naive height and the p of every chosen class whose line it lies on.
    """
    p1, p2 = built.basis
    a, b, c = (float(pari.ellheight(e, s, t)) for s, t in ((p1, p1), (p1, p2), (p2, p2)))
    top = WINDOW * built.second.bound
    mm, nn = (math.isqrt(math.floor(top * side / (a * c - b * b))) for side in (c, a))
    rows = []
    for m in range(mm + 1):
        for n in range(-nn if m else 1, nn + 1):
            hat = a * m * m + 2 * b * m * n + c * n * n
            if hat > top:
                continue
            pt = pari.elladd(e, pari.ellmul(e, p1, m), pari.ellmul(e, p2, n))
            point = (Fraction(str(pt[0])), Fraction(str(pt[1])))
            on = [str(k.p) for k in ks if sieve.scalar(k.fibres, point)]
            rows.append(f'{label}\t{m}\t{n}\t{hat:.6f}\t{naive(point[0])}\t{" ".join(on) or "-"}')
    return rows


def main(argv: Sequence[str] | None = None) -> None:
    """Run the algorithm per curve and write size.json and size.tsv."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--curves', default=','.join(CURVES))
    parser.add_argument('--data', type=Path, nargs='+', required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    lines = {parse(line).label: line for path in args.data for line in path.read_text().splitlines()}
    out: dict[str, Any] = {}
    rows = [HEADER]
    for label in args.curves.split(','):
        curve = parse(lines[label])
        e = pari.ellinit(list(curve.ainvs))
        built = manin(e, cps(e), regulator(e))
        best = rebuild.chosen(rebuild.klasses(e, shadows(args.out / 'shadows.tsv', label)))
        cut = pruned(e, best, built) if best else None  # no shadow could be computed on the curves far out
        out[label] = report(e, built, [gp(g) for g in curve.gens]) | {'shadows': cut}
        rows += lattice(label, e, built, best)
    (args.out / 'size.tsv').write_text('\n'.join(rows) + '\n')
    (args.out / 'size.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
