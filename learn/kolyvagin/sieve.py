"""Shadows as sieve conditions: which rational x = a/s² a Kolyvagin class allows, with no point of E(Q) supplied.

A nonzero class τ_{ℓ,p} = δ(x) is seen only through the derived point's image W_q in E(F_q) at split primes q.
At each q a homomorphism φ_q: E(F_q) → F_p with kernel pE(F_q) turns that into a condition on any rational R in
the coset x + pE(Q): φ_q(R) = φ_q(W_q), or, for the line F_p^×·x, φ_q(R) = c·φ_q(W_q) with one c for every q.
On an x-coordinate alone the sign of R is lost, so the coset test there is φ_q = ±φ_q(W_q). `standard` is the
test every search already makes: x mod q is the abscissa of a point of E(F_q).
"""

import math
import time
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import cast

import numpy as np
from numpy.typing import NDArray

from kolyvagin import heegner
from kolyvagin.heegner import Gen, Image, pari

type Ainvs = tuple[int, int, int, int, int]
type Affine = tuple[int, int] | None
type Mask = NDArray[np.bool_]
type Point = tuple[Fraction, Fraction]

MODES = ('standard', 'line', 'coset')


def add(a: Ainvs, q: int, u: Affine, v: Affine) -> Affine:
    """The sum u + v on y² + a1xy + a3y = x³ + a2x² + a4x + a6 over F_q, None the point at infinity."""
    if u is None or v is None:
        return v if u is None else u
    (x1, y1), (x2, y2) = u, v
    a1, a2, a3, a4, _ = a
    if x1 == x2 and (y1 + y2 + a1 * x2 + a3) % q == 0:
        return None
    if x1 == x2:
        slope = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) * pow(2 * y1 + a1 * x1 + a3, -1, q)
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, q)
    x3 = (slope * slope + a1 * slope - a2 - x1 - x2) % q
    return x3, (-(slope + a1) * x3 - (y1 - slope * x1) - a3) % q


@dataclass(frozen=True)
class Fibre:
    """E(F_q) for one q: which x are abscissas, φ_q of one point above each (its y kept), and φ_q(W_q)."""

    on: Mask
    p: int
    q: int
    target: int
    value: NDArray[np.int64]
    y: NDArray[np.int64]

    def allowed(self, mode: str) -> Mask:
        """The x mod q (index q: the point at infinity) a point in the class's coset or line may reduce to."""
        if mode == 'standard':
            return self.on
        if mode == 'line':
            return cast('Mask', self.on & ((self.value != 0) == (self.target != 0)))
        return cast('Mask', self.on & ((self.value == self.target) | (self.value == -self.target % self.p)))

    def signed(self, point: Point) -> int:
        """φ_q of a rational point."""
        x, y = point
        if x.denominator % self.q == 0:
            return 0
        u = x.numerator * pow(x.denominator, -1, self.q) % self.q
        v = y.numerator * pow(y.denominator, -1, self.q) % self.q
        return int(self.value[u]) if v == self.y[u] else -int(self.value[u]) % self.p


def fibre(e: Gen, q: int, p: int, image: Image) -> Fibre:
    """E(F_q) walked from PARI's generators in exact arithmetic, every point labelled by φ_q."""
    eq = pari.ellinit(e, q)
    value = cast('Callable[[Gen], int]', heegner.functional(eq, p))
    a = cast('Ainvs', tuple(int(c) % q for c in pari.ellinit(e)[:5]))
    _, cyc, gens = heegner.GROUP(eq)
    steps = [(int(c), (int(pari.lift(g[0])), int(pari.lift(g[1]))), value(g)) for c, g in zip(cyc, gens, strict=True)]
    on = np.zeros(q + 1, dtype=np.bool_)
    phi = np.zeros(q + 1, dtype=np.int64)
    ys = np.zeros(q + 1, dtype=np.int64)
    on[q] = True
    rows: list[tuple[Affine, int]] = [(None, 0)]
    for order, g, v in steps:
        out = []
        for start, w in rows:
            point = start
            for i in range(order):
                out.append((point, (w + i * v) % p))
                point = add(a, q, point, g)
        rows = out
    for point, w in rows:
        if point is not None:
            on[point[0]], phi[point[0]], ys[point[0]] = True, w, point[1]
    return Fibre(on=on, p=p, q=q, target=value(heegner.lift(image, q)), value=phi, y=ys)


def abscissas(a: Ainvs, q: int) -> Mask:
    """The standard sieve at an odd q of good reduction: x mod q is an abscissa when (2y + a1x + a3)² is a square."""
    x = np.arange(q, dtype=np.int64)
    b2, b4, b6 = (a[0] ** 2 + 4 * a[1]) % q, (2 * a[3] + a[0] * a[2]) % q, (a[2] ** 2 + 4 * a[4]) % q
    disc = (((4 * x + b2) % q * x % q + 2 * b4) % q * x % q + b6) % q
    power, base, k = np.ones(q, dtype=np.int64), disc, (q - 1) // 2
    while k:
        power = power * base % q if k & 1 else power
        base, k = base * base % q, k >> 1
    return np.append((disc == 0) | (power == 1), True)


def scalar(fibres: Sequence[Fibre], point: Point) -> int | None:
    """The c with φ_q(R) = c·φ_q(W_q) at every q: 0 when R is p-divisible at every q, None when no c fits."""
    for c in range(fibres[0].p):
        if all(f.signed(point) == c * f.target % f.p for f in fibres):
            return c
    return None


def mobius_count(n: int, s: int) -> int:
    """How many a in [1, n] are prime to s."""
    primes = [int(r) for r in pari.factor(s)[0]] if s > 1 else []
    total = 0
    for mask in range(1 << len(primes)):
        d = math.prod(r for i, r in enumerate(primes) if mask >> i & 1)
        total += (-1) ** mask.bit_count() * (n // d)
    return total


def grid(h: int) -> int:
    """Every x = a/s² with gcd(a, s) = 1 and naive height max(|a|, s²) ≤ h: the blind search's candidates.

    ≤, as ellratpoints does: its manual says "less than", but at h = 10 it returns 10/9 on 389a1.
    """
    return sum(2 * mobius_count(h, s) + (s == 1) for s in range(1, math.isqrt(h) + 1))


def residues(mask: Mask, q: int, s: int) -> NDArray[np.int64]:
    """The a mod q with a/s² allowed by `mask` (a prime to s)."""
    if s % q == 0:
        return np.arange(1, q, dtype=np.int64) if mask[q] else np.zeros(0, dtype=np.int64)
    return np.flatnonzero(mask[:q]).astype(np.int64) * (s * s % q) % q


def crt(r: NDArray[np.int64], m: int, t: NDArray[np.int64], q: int) -> NDArray[np.int64]:
    """Every residue mod m·q that is ≡ some r mod m and ≡ some t mod q."""
    k = (t[None, :] - r[:, None]) * pow(m, -1, q) % q
    return cast('NDArray[np.int64]', (r[:, None] + m * k).ravel())


def on_curve(a: Ainvs, x: Fraction) -> Point | None:
    """(x, y) on E when x is an abscissa of a rational point, else None."""
    b2, b4, b6 = a[0] ** 2 + 4 * a[1], 2 * a[3] + a[0] * a[2], a[2] ** 2 + 4 * a[4]
    n, d = x.numerator, x.denominator
    s = math.isqrt(d)
    disc = 4 * n**3 + b2 * n * n * d + 2 * b4 * n * d * d + b6 * d**3  # (2y + a1x + a3)² · s⁶
    root = math.isqrt(disc) if disc >= 0 else -1
    if root * root != disc:
        return None
    return x, (Fraction(root, s**3) - a[0] * x - a[2]) / 2


@dataclass(frozen=True)
class Found:
    """What a search reached: the points, the candidates it generated and kept, and how long it took."""

    generated: int
    points: tuple[Point, ...]
    seconds: float
    survivors: int


def search(a: Ainvs, masks: Sequence[tuple[int, Mask]], h: int, cap: int = 10**6) -> Found:
    """Every rational point of naive height ≤ h whose x passes every mask, the masks' primes taken mod q.

    Per denominator s², the allowed a are built by the Chinese remainder theorem from the most selective primes
    while their product stays under `cap`, then the other primes filter what is left; work is the count built.
    """
    start = time.monotonic()
    found: list[Point] = []
    generated = survivors = 0
    for s in range(1, math.isqrt(h) + 1):
        sets = sorted(((len(r) / q, q, r) for q, m in masks if len(r := residues(m, q, s)) < q), key=lambda t: t[0])
        r, m, rest = np.zeros(1, dtype=np.int64), 1, []
        for _, q, t in sets:
            if m * q <= cap:
                r, m = crt(r, m, t, q), m * q
            else:
                rest.append((q, t))
        ks = np.arange(-(h // m) - 1, h // m + 1, dtype=np.int64)
        cand = (ks[:, None] * m + r[None, :]).ravel()
        cand = cand[np.abs(cand) <= h]
        generated += len(cand)
        cand = cand[np.gcd(cand, s) == 1]
        for q, t in rest:
            keep = np.zeros(q, dtype=np.bool_)
            keep[t] = True
            cand = cand[keep[cand % q]]
        survivors += len(cand)
        found.extend(pt for c in cand.tolist() if (pt := on_curve(a, Fraction(c, s * s))) is not None)
    return Found(generated=generated, points=tuple(found), seconds=time.monotonic() - start, survivors=survivors)


def ladder(start: int, stop: int) -> Iterator[int]:
    """Heights 10, 20, 50, 100, … from `start` to `stop`."""
    h = 10
    while h <= stop:
        for m in (1, 2, 5):
            if start <= m * h <= stop:
                yield m * h
        h *= 10
