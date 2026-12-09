"""κ's line: the direction of Darmon–Rotger's generalised Kato class on 389a1, set against the Kolyvagin shadows.

Castella–Hsieh (arXiv:1809.09066, Cor. 5.1) put the class, as an element of E(Q) ⊗ L, at a nonzero scalar times
P ⊗ log_p Q − Q ⊗ log_p P for any basis (P, Q). The scalar holds the L-data; the direction is (log_p Q, −log_p P),
which the two points alone fix. Read mod p it is a line in E(Q)/p, and when p ∤ #E(F_p) it is the kernel of
E(Q)/p → E(Q_p)/p: X lies in pE(Q_p) exactly when v_p(log_p X) ≥ 2. A Kolyvagin shadow is the same kind of object
at a prime ℓ ≠ p, the kernel of E(Q)/p → E(F_ℓ)/p. `python -m kolyvagin.kato --out <dir>` computes log_p of the two
points two ways, the line, and every shadow at the primes ℓ with p | ℓ + 1 and p | a_ℓ in each window of `WINDOWS`,
counted by line; then the replication `SETS`, then `KUMMER`; it writes `kato.json`.

The replication, fixed before its counts were made. H₁, one-sided: among the ℓ whose shadow is a line, κ's line is
hit less often than 1/(p + 1); H₀: exactly 1/(p + 1). A p is admissible on a curve when p ∤ N, a_p ≢ 0 and
#E(F_p) ≢ 0 mod p, v_p(log_p P) = v_p(log_p Q) = 1, and #E(Q)_tors is prime to p. A cell is (curve, p, window) at an
admissible p, its statistic `tally`'s z = (k − n/(p + 1))/√(n·p/(p + 1)²) over the n line cases, k of them on κ's
line. The sets, none overlapping the windows above: A, 389a1 at p = 5, 7, 11, 13, 10⁷ < ℓ ≤ 10⁸; B, 389a1 at every
admissible 17 ≤ p ≤ 47, ℓ ≤ 10⁷; C, 433a1, 563a1 and 571b1 at every admissible p of 5, 7, 11, 13, ℓ ≤ 10⁷. Each set
and all cells together are combined by Stouffer's Σz/√k with equal weights, one-sided p = Φ(Z); the deficit counts as
replicated only if the combination over all cells has Z ≤ Φ⁻¹(0.05), and no cell is added, dropped or reweighted.

`KUMMER` checks at p = 5 the size of Q(E[p], (1/p)E(Q)) that the shadows' equidistribution rests on: Chebotarev in
the largest possible group M₂(F_p) ⋊ GL₂(F_p) against the primes ℓ at which P, Q or both are divisible by p in
E(F_ℓ), and Frobenius's (trace, determinant) against GL₂(F_p)'s.
"""

import argparse
import json
import math
from collections import Counter
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path
from statistics import NormalDist
from typing import Any

from kolyvagin import fp, heegner, run
from kolyvagin.heegner import Gen, pari

ALPHA = 0.05
CURVE = '389a1'
# a-invariants and a basis (P, Q) of E(Q), Cremona's allgens; on 389a1 his second generator (1, 0) is P + Q
CURVES = {
    '389a1': ((0, 1, 1, -2, 0), ((0, 0), (-1, 1))),
    '433a1': ((1, 0, 0, 0, 1), ((0, 1), (-1, 1))),
    '563a1': ((1, 1, 1, -15, 16), ((2, -2), (4, 4))),
    '571b1': ((0, 1, 1, -4, 2), ((1, 0), (0, 1))),
}
DIGITS = 10
FIELDS = (-7, -8)  # Q(√−7), `run`'s first Heegner field for 389a1, and Q(√−2), Castella–Hsieh's K at p = 11
KUMMER = (5, 1_000_000)  # p, and the bound on ℓ
LIFT = 6  # k in log X ≡ t(pᵏ·n·X)/(pᵏ·n) mod p^(k+2)
PS = (5, 7, 11, 13)
SETS = {
    'A': (('389a1', PS, (10_000_000, 100_000_000)),),
    'B': (('389a1', (17, 19, 23, 29, 31, 37, 41, 43, 47), (0, 10_000_000)),),
    'C': tuple((c, PS, (0, 10_000_000)) for c in ('433a1', '563a1', '571b1')),
}
STEP = 2_000_000  # ℓ per job in the pool
WINDOWS = ((0, 2_000_000), (2_000_000, 10_000_000))  # the census, then a fresh sample to test what it shows

SERIES_FREE = pari(
    '(E, X, p, n, k, N) -> my(R = ellmul(E, [X[1] + O(p^N), X[2] + O(p^N)], n * p^k)); -R[1] / R[2] / (n * p^k)',
)

type Job = tuple[str, tuple[int, ...], int, int]
type Shadows = list[tuple[int, str]]


@cache
def curve(label: str) -> tuple[Gen, tuple[Gen, Gen], int]:
    """E, its basis (P, Q) and its conductor."""
    ainvs, (p, q) = CURVES[label]
    e = pari.ellinit(list(ainvs))
    return e, (pari(list(p)), pari(list(q))), int(pari.ellglobalred(e)[0])


def card(e: Gen, p: int) -> int:
    """#E(F_p)."""
    return int(pari.ellcard(pari.ellinit(e, p)))


def log(e: Gen, x: Gen, p: int, digits: int) -> Gen:
    """log_p X as PARI gives it: `ellpadiclog` takes only the formal group, so on n·X, n = #E(F_p), over n."""
    n = card(e, p)
    return pari.ellpadiclog(e, p, digits, pari.ellmul(e, x, n)) / n


def log_series_free(e: Gen, x: Gen, p: int, k: int, scale: int = 10) -> Gen:
    """log_p X with no series: t = −x/y at pᵏ·n·X has v ≥ k + 1, and log t = t + O(t²), so t/(pᵏ·n) mod p^(k+2).

    `ellmul` loses p-adic digits along its addition chain; at scale·(k + 2) digits with scale 4, Q on 389a1 at p = 43
    comes out as the point at infinity, so the default is 10.
    """
    return SERIES_FREE(e, x, p, card(e, p), k, scale * (k + 2)) + pari(f'O({p}^{k + 2})')


def residue(z: Gen, p: int) -> int:
    """A p-adic integer mod p."""
    return int(pari.lift(pari.Mod(pari.truncate(z), p)))


def line(label: str, p: int, digits: int = DIGITS, k: int = LIFT) -> dict[str, Any]:
    """κ's line mod p: log_p of P and Q both ways, the direction (log_p Q, −log_p P), E(Q)/p → E(Q_p)/p's kernel."""
    e, basis, n = curve(label)
    lp, lq = (log(e, x, p, digits) for x in basis)
    sp, sq = (log_series_free(e, x, p, k) for x in basis)
    valuations = [int(pari.valuation(z, p)) for z in (lp, lq)]
    m = min(valuations)
    kappa = fp.normalise((residue(lq / p**m, p), residue(-lp / p**m, p)), p)
    local = fp.kernel(lambda c: pari.valuation(c[0] * lp + c[1] * lq, p) >= 2, p)  # noqa: PLR2004 — pE(Q_p)
    ap = int(pari.ellap(e, p))
    return {
        'admissible': bool(n % p and ap % p and card(e, p) % p and int(pari.elltors(e)[0]) % p)
        and valuations == [1, 1],
        'agree': int(pari.valuation(lp / lq - sp / sq, p)),
        'ap': ap,
        'card': card(e, p),
        'kappa': run.show(kappa),
        'local': run.show(fp.line(local, p), 'all'),
        'log': [str(lp), str(lq)],
        'ratio': str(lp / lq),
        'valuations': valuations,
    }


def shadow(ef: Gen, points: Sequence[Gen], m: int, p: int) -> str:
    """The kernel of (a, b) ↦ m·(aP + bQ) on E(F_ℓ), m = #E(F_ℓ)/p, as a:b or `all`.

    With p | ℓ + 1, E[p] ⊄ E(F_ℓ), so E(F_ℓ)'s p-part is cyclic: m·X = 0 exactly when X ∈ pE(F_ℓ), and m·E(F_ℓ) is
    E(F_ℓ)[p], a line. With m·P = u·(m·Q) the kernel is P − uQ.
    """
    x, y = (pari.ellmul(ef, point, m) for point in points)
    if len(y) == 1:
        return 'all' if len(x) == 1 else '0:1'
    return f'1:{-int(pari.elllog(ef, x, y, p)) % p}'


def census(label: str, ps: Sequence[int], lo: int, hi: int) -> dict[int, Shadows]:
    """At each p of `ps`, each prime lo < ℓ ≤ hi, ℓ ∤ N, with p | ℓ + 1 and p | a_ℓ, and its shadow.

    p | ℓ + 1 rules out E[p] ⊂ E(F_ℓ), so E(F_ℓ)/p is a line and the kernel is never zero: a line, or all of E(Q)/p.
    """
    e, basis, n = curve(label)
    out: dict[int, Shadows] = {p: [] for p in ps}
    for ell in map(int, pari.primes([lo + 1, hi])):
        near = [p for p in ps if (ell + 1) % p == 0]
        a = int(pari.ellap(e, ell)) if near and n % ell else 1
        if hit := [p for p in near if a % p == 0]:
            one = pari.Mod(1, ell)
            ef = pari.ellinit(e, one)
            points = [heegner.REDUCE(b, one, ell) for b in basis]
            for p in hit:
                out[p].append((ell, shadow(ef, points, (ell + 1 - a) // p, p)))
    return out


def count(jobs: Sequence[Job], workers: int) -> list[dict[int, Shadows]]:
    """Each job's census, its window cut into pieces of `STEP` across the pool."""
    pieces = [(i, c, ps, a, min(a + STEP, hi)) for i, (c, ps, lo, hi) in enumerate(jobs) for a in range(lo, hi, STEP)]
    out: list[dict[int, Shadows]] = [{p: [] for p in ps} for _, ps, _, _ in jobs]
    with ProcessPoolExecutor(workers) as pool:
        found = pool.map(census, *[[piece[j] for piece in pieces] for j in range(1, 5)])
        for (i, *_), at in zip(pieces, found, strict=True):
            for p, shadows in at.items():
                out[i][p] += shadows
    return out


def lines(p: int) -> list[str]:
    """The p + 1 lines of F_p², Q first, then P + bQ for b = 0 … p − 1."""
    return ['0:1', *(f'1:{b}' for b in range(p))]


def upper(chi2: float, dof: int) -> float:
    """P(χ² ≥ chi2) on dof degrees of freedom."""
    return round(float(pari.incgam(pari(dof) / 2, pari(chi2) / 2) / pari.gamma(pari(dof) / 2)), 4)


def tally(shadows: Sequence[tuple[int, str]], p: int, kappa: str) -> dict[str, Any]:
    """The shadows counted by line against 1/(p + 1) each: χ² over the lines, and κ's line alone as a binomial."""
    count = Counter(s for _, s in shadows)
    n = len(shadows) - count['all']
    expected = n / (p + 1)
    chi2 = sum((count[s] - expected) ** 2 / expected for s in lines(p))
    z = (count[kappa] - expected) / math.sqrt(n * p / (p + 1) ** 2)
    return {
        'all': count['all'],
        'chi2': round(chi2, 3),
        'chi2_p': upper(chi2, p),
        'counts': [count[s] for s in lines(p)],
        'expected': round(expected, 2),
        'kappa': count[kappa],
        'lines': n,
        'z': round(z, 3),
        'z_p': round(math.erfc(abs(z) / math.sqrt(2)), 4),
    }


def combined(zs: Sequence[float]) -> dict[str, float]:
    """Stouffer's Σz/√k over k cells, each z from its own shadows: two-sided p, and one-sided Φ(Z) for a deficit."""
    z = sum(zs) / math.sqrt(len(zs))
    return {'lower': round(NormalDist().cdf(z), 4), 'z': round(z, 3), 'z_p': round(math.erfc(abs(z) / math.sqrt(2)), 4)}


def report(p: int, kappa: str, window: tuple[int, int], shadows: Sequence[tuple[int, str]]) -> dict[str, Any]:
    """One window at p: every shadow counted, then those at the ℓ inert in each field of `FIELDS`."""
    fields = {str(d): [s for s in shadows if int(pari.kronecker(d, s[0])) == -1] for d in FIELDS}
    return {
        'fields': {d: tally(fs, p, kappa) for d, fs in fields.items()},
        'primes': len(shadows),
        'window': list(window),
    } | tally(shadows, p, kappa)


def kummer(p: int, bound: int) -> dict[str, Any]:
    """Q(E[p], (1/p)E(Q)) at its largest, G = M₂(F_p) ⋊ GL₂(F_p), against 389a1's primes ℓ ≤ bound.

    Frobenius at ℓ is (τ, g), τ = (τP, τQ) ∈ E[p]², and X ∈ pE(F_ℓ) exactly when τX ∈ Im(g − 1). Over G: the share
    of ℓ with P and Q both divisible, the share with one point divisible, which every proper Kummer image E[p] ⊗ W,
    dim W ≤ 1, gives for both at least; and in the class tr g = 0, det g = −1 of the census's ℓ (p | a_ℓ, p | ℓ + 1)
    each shadow's share. Over the ℓ: the same shares, and (a_ℓ, ℓ) mod p against GL₂(F_p)'s (trace, determinant).
    """
    gl = [
        (a, b, c, d, (a + d) % p, (a * d - b * c) % p)
        for a, b, c, d in product(range(p), repeat=4)
        if (a * d - b * c) % p
    ]
    vectors = list(product(range(p), repeat=2))
    images = {g: {(((g[0] - 1) * x + g[1] * y) % p, (g[2] * x + (g[3] - 1) * y) % p) for x, y in vectors} for g in gl}
    shares = [Fraction(len(im), p * p) for im in images.values()]
    shadows: Counter[str] = Counter()
    for im in (im for g, im in images.items() if g[4:] == (0, p - 1)):
        for tp, tq in product(vectors, repeat=2):
            kernel = [
                c for c in vectors if ((c[0] * tp[0] + c[1] * tq[0]) % p, (c[0] * tp[1] + c[1] * tq[1]) % p) in im
            ]
            shadows[run.show(fp.line(kernel, p), 'all')] += 1
    e, basis, n = curve(CURVE)
    seen: Counter[tuple[int, ...]] = Counter()
    for ell in (ell for ell in map(int, pari.primes([2, bound])) if n * p % ell):
        member = heegner.divisible(pari.ellinit(e, ell), p)
        dp, dq = (int(member(heegner.REDUCE(x, pari.Mod(1, ell), ell))) for x in basis)
        seen[int(pari.ellap(e, ell)) % p, ell % p, dp, dq] += 1
    primes = seen.total()
    trdet = Counter(g[4:] for g in gl)
    found: Counter[tuple[int, ...]] = Counter()
    for k, v in seen.items():
        found[k[:2]] += v
    chi2 = sum((found[k] - primes * v / len(gl)) ** 2 / (primes * v / len(gl)) for k, v in trdet.items())
    both = sum(s * s for s in shares) / len(gl)
    both_seen = sum(v for k, v in seen.items() if k[2:] == (1, 1))
    return {
        'bound': bound,
        'class': {s: str(Fraction(c, shadows.total())) for s, c in sorted(shadows.items())},
        'group': len(gl) * p**4,
        'p': p,
        'predicted': {'both': str(both), 'one': str(sum(shares) / len(gl))},
        'primes': primes,
        'seen': {
            'both': both_seen,
            'p': sum(v for k, v in seen.items() if k[2]),
            'q': sum(v for k, v in seen.items() if k[3]),
        },
        'trdet': {'chi2': round(chi2, 2), 'chi2_p': upper(chi2, len(trdet) - 1), 'classes': len(trdet)},
        'z_both': round((both_seen - primes * float(both)) / math.sqrt(primes * float(both * (1 - both))), 3),
    }


def replication(workers: int) -> dict[str, Any]:
    """`SETS` as the module's docstring fixes them: κ's line at every candidate p, the cells at the admissible ones."""
    rows = [(name, c, ps, w) for name, s in SETS.items() for c, ps, w in s]
    candidates: dict[str, dict[str, Any]] = {}
    for _, c, ps, _ in rows:
        candidates[c] = candidates.get(c, {}) | {str(p): line(c, p) for p in ps}
    found = count(
        [(c, tuple(p for p in ps if candidates[c][str(p)]['admissible']), *w) for _, c, ps, w in rows], workers
    )
    sets: dict[str, Any] = {name: {'cells': []} for name in SETS}
    for (name, c, _, w), at in zip(rows, found, strict=True):
        sets[name]['cells'] += [
            {'curve': c, 'line': (kappa := candidates[c][str(p)]['kappa']), 'p': p, 'window': list(w)}
            | tally(shadows, p, kappa)
            for p, shadows in at.items()
        ]
    for s in sets.values():
        s.update(combined([cell['z'] for cell in s['cells']]))
    every = combined([cell['z'] for s in sets.values() for cell in s['cells']])
    cells = sum(len(s['cells']) for s in sets.values())
    return {
        'all': every | {'cells': cells, 'replicated': every['z'] <= NormalDist().inv_cdf(ALPHA)},
        'candidates': candidates,
        'sets': sets,
    }


def main(argv: Sequence[str] | None = None) -> None:
    """κ's line at each p, the shadows' census in each window, the replication, the Kummer check, and kato.json."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--ps', default=','.join(map(str, PS)))
    parser.add_argument('--windows', default=','.join(f'{lo}:{hi}' for lo, hi in WINDOWS))
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    ps = tuple(int(p) for p in args.ps.split(','))
    windows = [(int(lo), int(hi)) for lo, hi in (w.split(':') for w in args.windows.split(','))]
    found = count([(CURVE, ps, lo, hi) for lo, hi in windows], args.workers)
    out: dict[str, Any] = {'basis': [str(x) for x in curve(CURVE)[1]], 'curve': CURVE, 'p': {}}
    for p in ps:
        kappa = line(CURVE, p)
        reports = [report(p, kappa['kappa'], w, at[p]) for w, at in zip(windows, found, strict=True)]
        out['p'][str(p)] = kappa | {'census': reports}
    out['combined'] = [
        combined([out['p'][str(p)]['census'][i]['z'] for p in ps]) | {'window': list(w)} for i, w in enumerate(windows)
    ]
    out['replication'] = replication(args.workers)
    out['kummer'] = kummer(*KUMMER)
    (args.out / 'kato.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
