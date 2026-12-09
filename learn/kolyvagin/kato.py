"""κ's line: the direction of Darmon–Rotger's generalised Kato class on 389a1, set against the Kolyvagin shadows.

Castella–Hsieh (arXiv:1809.09066, Cor. 5.1) put the class, as an element of E(Q) ⊗ L, at a nonzero scalar times
P ⊗ log_p Q − Q ⊗ log_p P for any basis (P, Q). The scalar holds the L-data; the direction is (log_p Q, −log_p P),
which the two points alone fix. Read mod p it is a line in E(Q)/p, and when p ∤ #E(F_p) it is the kernel of
E(Q)/p → E(Q_p)/p: X lies in pE(Q_p) exactly when v_p(log_p X) ≥ 2. A Kolyvagin shadow is the same kind of object
at a prime ℓ ≠ p, the kernel of E(Q)/p → E(F_ℓ)/p. `python -m kolyvagin.kato --out <dir>` computes log_p of the two
points two ways, the line, and every shadow at the primes ℓ with p | ℓ + 1 and p | a_ℓ in each window of `WINDOWS`,
counted by line; it writes `kato.json`.
"""

import argparse
import json
import math
from collections import Counter
from collections.abc import Sequence
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

from kolyvagin import fp, heegner, run
from kolyvagin.heegner import Gen, pari

AINVS = (0, 1, 1, -2, 0)  # 389a1
BASIS = (pari([0, 0]), pari([-1, 1]))  # P and Q; Cremona's second generator (1, 0) is P + Q
CURVE = '389a1'
DIGITS = 10
FIELDS = (-7, -8)  # Q(√−7), `run`'s first Heegner field for 389a1, and Q(√−2), Castella–Hsieh's K at p = 11
LIFT = 6  # k in log X ≡ t(pᵏ·n·X)/(pᵏ·n) mod p^(k+2)
PS = (5, 7, 11, 13)
WINDOWS = ((0, 2_000_000), (2_000_000, 10_000_000))  # the census, then a fresh sample to test what it shows

E = pari.ellinit(list(AINVS))
SERIES_FREE = pari(
    '(E, X, p, n, k, N) -> my(R = ellmul(E, [X[1] + O(p^N), X[2] + O(p^N)], n * p^k)); -R[1] / R[2] / (n * p^k)',
)


def card(p: int) -> int:
    """#E(F_p)."""
    return int(pari.ellcard(pari.ellinit(E, p)))


def log(x: Gen, p: int, digits: int) -> Gen:
    """log_p X as PARI gives it: `ellpadiclog` takes only the formal group, so on n·X, n = #E(F_p), over n."""
    n = card(p)
    return pari.ellpadiclog(E, p, digits, pari.ellmul(E, x, n)) / n


def log_series_free(x: Gen, p: int, k: int) -> Gen:
    """log_p X with no series: t = −x/y at pᵏ·n·X has v ≥ k + 1, and log t = t + O(t²), so t/(pᵏ·n) mod p^(k+2)."""
    return SERIES_FREE(E, x, p, card(p), k, 4 * (k + 2)) + pari(f'O({p}^{k + 2})')


def residue(z: Gen, p: int) -> int:
    """A p-adic integer mod p."""
    return int(pari.lift(pari.Mod(pari.truncate(z), p)))


def line(p: int, digits: int = DIGITS, k: int = LIFT) -> dict[str, Any]:
    """κ's line mod p: log_p of P and Q both ways, the direction (log_p Q, −log_p P), and E(Q)/p → E(Q_p)/p's kernel."""
    lp, lq = (log(x, p, digits) for x in BASIS)
    sp, sq = (log_series_free(x, p, k) for x in BASIS)
    m = min(int(pari.valuation(lp, p)), int(pari.valuation(lq, p)))
    kappa = fp.normalise((residue(lq / p**m, p), residue(-lp / p**m, p)), p)
    local = fp.kernel(lambda c: pari.valuation(c[0] * lp + c[1] * lq, p) >= 2, p)  # noqa: PLR2004 — pE(Q_p)
    return {
        'agree': int(pari.valuation(lp / lq - sp / sq, p)),
        'card': card(p),
        'kappa': run.show(kappa),
        'local': run.show(fp.line(local, p), 'all'),
        'log': [str(lp), str(lq)],
        'ratio': str(lp / lq),
    }


def census(p: int, lo: int, hi: int) -> list[tuple[int, str]]:
    """Each prime lo < ℓ ≤ hi, ℓ ∤ N·p, with p | ℓ + 1 and p | a_ℓ, and its shadow: the kernel of E(Q)/p → E(F_ℓ)/p.

    p | ℓ + 1 rules out E[p] ⊂ E(F_ℓ), so E(F_ℓ)/p is a line and the kernel is never zero: a line, or all of E(Q)/p.
    """
    bad = int(pari.ellglobalred(E)[0])
    out = []
    for ell in map(int, pari.primes([lo + 1, hi])):
        if (ell + 1) % p == 0 == int(pari.ellap(E, ell)) % p and bad * p % ell:
            vectors = heegner.local_kernel(E, BASIS, p, ell)
            out.append((ell, run.show(fp.line(vectors, p), 'all')))
    return out


def lines(p: int) -> list[str]:
    """The p + 1 lines of F_p², Q first, then P + bQ for b = 0 … p − 1."""
    return ['0:1', *(f'1:{b}' for b in range(p))]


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
        'chi2_p': round(float(pari.incgam(pari(p) / 2, pari(chi2) / 2) / pari.gamma(pari(p) / 2)), 4),
        'counts': [count[s] for s in lines(p)],
        'expected': round(expected, 2),
        'kappa': count[kappa],
        'lines': n,
        'z': round(z, 3),
        'z_p': round(math.erfc(abs(z) / math.sqrt(2)), 4),
    }


def combined(zs: Sequence[float]) -> dict[str, float]:
    """κ's line at every p of one window at once: Stouffer's Σz/√k over the k primes p, each z from its own shadows."""
    z = sum(zs) / math.sqrt(len(zs))
    return {'z': round(z, 3), 'z_p': round(math.erfc(abs(z) / math.sqrt(2)), 4)}


def report(p: int, kappa: str, window: tuple[int, int], shadows: Sequence[tuple[int, str]]) -> dict[str, Any]:
    """One window at p: every shadow counted, then those at the ℓ inert in each field of `FIELDS`."""
    fields = {str(d): [s for s in shadows if int(pari.kronecker(d, s[0])) == -1] for d in FIELDS}
    return {
        'fields': {d: tally(fs, p, kappa) for d, fs in fields.items()},
        'primes': len(shadows),
        'window': list(window),
    } | tally(shadows, p, kappa)


def main(argv: Sequence[str] | None = None) -> None:
    """κ's line at each p, the shadows' census in each window, and kato.json."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--ps', default=','.join(map(str, PS)))
    parser.add_argument('--windows', default=','.join(f'{lo}:{hi}' for lo, hi in WINDOWS))
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    ps = [int(p) for p in args.ps.split(',')]
    windows = [(int(lo), int(hi)) for lo, hi in (w.split(':') for w in args.windows.split(','))]
    jobs = [(p, lo, hi) for p in ps for lo, hi in windows]
    with ProcessPoolExecutor(args.workers) as pool:
        found = dict(zip(jobs, pool.map(census, *zip(*jobs, strict=True)), strict=True))
    out: dict[str, Any] = {'basis': [str(x) for x in BASIS], 'curve': CURVE, 'p': {}}
    for p in ps:
        kappa = line(p)
        out['p'][str(p)] = kappa | {'census': [report(p, kappa['kappa'], w, found[p, *w]) for w in windows]}
    out['combined'] = [
        combined([out['p'][str(p)]['census'][i]['z'] for p in ps]) | {'window': list(w)} for i, w in enumerate(windows)
    ]
    (args.out / 'kato.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
