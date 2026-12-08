"""Where a rational point sits on the real torus, and every way of writing the same answer.

A real point P has elliptic logarithm z(P) in C/Λ. The convention, stated once: Λ = Zω1 + Zω2 with ω1 the real
period, and z(P) = t·ω1 + c·ω2/2 with t ∈ [0, 1) and c ∈ {0, 1}. c = 0 is the identity component of E(R), the
branch running to infinity; c = 1 is the egg, the other real component, present only when Δ > 0 (then ω2 is
purely imaginary, and ω2/2 lands on the egg's 2-torsion point at the least root e3). When Δ < 0 the real locus
is one circle and c = 0 always. The map P ↦ (t, c) is a homomorphism to R/Z × Z/2, so sums of points are sums of
positions, which is what makes the orbits below linear.
"""

import cmath
import itertools
import math
from fractions import Fraction

import numpy as np
from numpy.typing import NDArray

type Ainvs = tuple[int, int, int, int, int]
type Position = tuple[float, int]
type Matrix = tuple[tuple[int, int], tuple[int, int]]

CARLSON_STEPS = 40
NEWTON = 6
REAL = 1e-6
TIE = 1e-9
SEARCH = range(-2, 3)


def carlson_rf(x: complex, y: complex, z: complex) -> complex:
    """Carlson's R_F(x, y, z) = ½∫₀^∞ dt/√((t+x)(t+y)(t+z)) by duplication; each step quarters the spread."""
    for _ in range(CARLSON_STEPS):
        sx, sy, sz = cmath.sqrt(x), cmath.sqrt(y), cmath.sqrt(z)
        lam = sx * sy + sy * sz + sz * sx
        x, y, z = (x + lam) / 4, (y + lam) / 4, (z + lam) / 4
    return 1 / cmath.sqrt((x + y + z) / 3)


def roots(ainvs: Ainvs) -> tuple[complex, complex, complex]:
    """The roots of f = 4x³ + b2·x² + 2b4·x + b6, to float precision even when two nearly coincide.

    Three real roots come as e1 > e2 > e3; with one, e1 is it and e2, e3 the conjugate pair (Im e2 > 0). Floats
    cannot split a near-double root, so only the isolated real root r is found numerically, by Newton on f
    evaluated exactly; the other two follow from exact integers: their sum −b2/4 − r, and their difference
    squared Δ/f′(r)², since Δ = 16·∏(e_i − e_j)² and f′(r) = 4∏(r − e_j).
    """
    a1, a2, a3, a4, a6 = ainvs
    b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    disc = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6

    def slope(x: float) -> float:
        return 12 * x * x + 2 * b2 * x + 2 * b4

    guesses = [complex(e) for e in np.roots([4.0, float(b2), float(2 * b4), float(b6)])]
    # Δ < 0: the real root, least imaginary part; Δ > 0: the root where f is steepest, farthest from the others
    r = min(guesses, key=lambda e: abs(e.imag) if disc < 0 else -abs(slope(e.real))).real
    for _ in range(NEWTON):
        exact = Fraction(r)
        r = float(exact - (((4 * exact + b2) * exact + 2 * b4) * exact + b6) / slope(r))
    half = (-b2 / 4 - r) / 2
    gap = cmath.sqrt(disc) / abs(slope(r)) / 2
    if disc < 0:
        return complex(r), half + gap, half - gap
    e1, e2, e3 = sorted((r, half + gap.real, half - gap.real), reverse=True)
    return complex(e1), complex(e2), complex(e3)


def real_period(ainvs: Ainvs) -> float:
    """ω1 = 2∫_{e1}^∞ dx/√(4x³ + b2·x² + 2b4·x + b6) = 2·R_F(0, e1 − e2, e1 − e3)."""
    e1, e2, e3 = roots(ainvs)
    return 2 * carlson_rf(0, e1 - e2, e1 - e3).real


def elliptic_log(ainvs: Ainvs, point: tuple[float, float]) -> Position:
    """(t, c) of a real point by Carlson's integral, independent of PARI's AGM.

    On the identity component, ∫_x^∞ dx/√(4Π(x − e_i)) = R_F(x − e1, x − e2, x − e3) ∈ (0, ω1/2], the position
    when ℘′ = 2y + a1·x + a3 < 0 and ω1 minus it when ℘′ > 0. An egg point P is first moved to P + T3, T3 the
    2-torsion point at e3: x′ = e3 + (e3 − e1)(e3 − e2)/(x − e3), and ℘′ changes sign.
    """
    a1, _, a3, _, _ = ainvs
    x, y = point
    e1, e2, e3 = roots(ainvs)
    slope = 2 * y + a1 * x + a3
    # no real point has e2 < x < e1, so the midpoint splits the components safely past rounding at e1 or e2
    egg = e3.imag == 0 and x < (e1.real + e2.real) / 2
    if egg:
        gap = x - e3.real
        x = e3.real + ((e3 - e1) * (e3 - e2)).real / gap if gap else math.inf
        slope = -slope
    half = carlson_rf(x - e1, x - e2, x - e3).real if math.isfinite(x) else 0.0
    w1 = 2 * carlson_rf(0, e1 - e2, e1 - e3).real
    u = half if slope < 0 else w1 - half
    return (u / w1) % 1.0, int(egg)


def to_circle(z: complex, w1: float, w2: complex) -> Position:
    """(t, c) from a lattice point z ∈ C written by PARI, ω1 real: z = m·ω1 + n·ω2 with 2n an integer."""
    n = z.imag / w2.imag
    twice = round(2 * n)
    if abs(2 * n - twice) > REAL:
        msg = f'z = {z} is not a real point of the lattice ({w1}, {w2})'
        raise ValueError(msg)
    whole = math.floor(twice / 2)
    return ((z.real - whole * w2.real) / w1) % 1.0, twice % 2


def torsion_group(gens: list[Position], orders: tuple[int, ...]) -> list[Position]:
    """Every torsion point's position: all combinations a·T1 + b·T2 of the torsion generators."""
    group: list[Position] = [(0.0, 0)]
    for (t, c), n in zip(gens, orders, strict=True):
        group = [((s + k * t) % 1.0, (d + k * c) % 2) for s, d in group for k in range(n)]
    return group


def orbit_rank1(p: Position, torsion: list[Position]) -> NDArray[np.float64]:
    """The positions of ±P + T, T torsion: every generator a rank-1 curve could have been given."""
    t = p[0]
    return np.array(sorted({round((s * t + u) % 1.0, 12) % 1.0 for s in (1, -1) for u, _ in torsion}))


def gram(matrix: Matrix, h: NDArray[np.float64]) -> NDArray[np.float64]:
    """The height pairing matrix M·H·Mᵀ of the basis whose rows are M's, over the basis of H."""
    m = np.array(matrix, dtype=np.float64)
    return np.asarray(m @ h @ m.T, dtype=np.float64)


def is_reduced(g: NDArray[np.float64], least: NDArray[np.float64]) -> bool:
    """Lagrange–Gauss reduced with ⟨P, Q⟩ ≥ 0, and as short as the reduced pair `least` (to TIE, relative)."""
    tol = TIE * least[0, 0]
    return bool(
        abs(g[0, 0] - least[0, 0]) <= tol
        and abs(g[1, 1] - least[1, 1]) <= tol
        and -tol <= g[0, 1] <= g[0, 0] / 2 + tol,
    )


def reduce(h: NDArray[np.float64]) -> Matrix:
    """Lagrange–Gauss: rows over (P, Q) of a basis with ĥ(P) ≤ ĥ(Q) and 0 ≤ ⟨P, Q⟩ ≤ ĥ(P)/2."""
    p, q = [1, 0], [0, 1]
    while True:
        g = gram(((p[0], p[1]), (q[0], q[1])), h)
        if g[0, 0] > g[1, 1]:
            p, q = q, p
            continue
        # stop at |⟨P, Q⟩| ≤ ĥ(P)/2 to TIE: a pairing at the bound would otherwise flip between ±½ forever
        if abs(g[0, 1]) <= g[0, 0] * (1 + TIE) / 2:
            break
        m = round(g[0, 1] / g[0, 0])
        q = [q[0] - m * p[0], q[1] - m * p[1]]
    if g[0, 1] < 0:
        q = [-q[0], -q[1]]
    return (p[0], p[1]), (q[0], q[1])


def reduced_bases(h: NDArray[np.float64]) -> list[Matrix]:
    """Every basis as reduced as `reduce`'s: its images under unimodular changes with entries in −2..2.

    The pair (−P, −Q) is always among them; a square lattice adds (Q, P) and kin, a hexagonal one six more.
    """
    found = reduce(h)
    least = gram(found, h)
    bases = []
    for a, b, c, d in itertools.product(SEARCH, repeat=4):
        if abs(a * d - b * c) != 1:
            continue
        rows: Matrix = (
            (a * found[0][0] + b * found[1][0], a * found[0][1] + b * found[1][1]),
            (c * found[0][0] + d * found[1][0], c * found[0][1] + d * found[1][1]),
        )
        if is_reduced(gram(rows, h), least):
            bases.append(rows)
    return bases


def positions(matrix: Matrix, p: Position, q: Position) -> tuple[Position, Position]:
    """The positions of the basis whose rows are M's over (P, Q): linear, mod 1 and mod 2."""
    return tuple(  # type: ignore[return-value]
        ((a * p[0] + b * q[0]) % 1.0, (a * p[1] + b * q[1]) % 2) for a, b in matrix
    )


def canonical_rank2(h: NDArray[np.float64], p: Position, q: Position) -> tuple[Position, Position]:
    """The stated target of a rank-2 curve.

    Reduce (ĥ(P) ≤ ĥ(Q), 0 ≤ ⟨P, Q⟩ ≤ ĥ(P)/2); of (P, Q) and (−P, −Q) keep the one with t(P) ≤ ½; among bases
    equally reduced, take the least (t(P), t(Q)). The given torsion translates are kept as they come.
    """
    candidates = [positions(m, p, q) for m in reduced_bases(h)]
    return min((pp, qq) for pp, qq in candidates if pp[0] <= 1 / 2)


def orbit_rank2(
    h: NDArray[np.float64],
    p: Position,
    q: Position,
    torsion: list[Position],
) -> NDArray[np.float64]:
    """Every (t(P), t(Q)) of an equally reduced basis, each generator moved by any torsion point."""
    found = set()
    for m in reduced_bases(h):
        pp, qq = positions(m, p, q)
        for (u, _), (v, _) in itertools.product(torsion, repeat=2):
            found.add((round((pp[0] + u) % 1.0, 12) % 1.0, round((qq[0] + v) % 1.0, 12) % 1.0))
    return np.array(sorted(found))
