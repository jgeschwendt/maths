"""One curve's inputs and target, computed by PARI.

Inputs are what the equation and the L-function side know: a_p/(2√p) for the first primes, log N, the root
number, the torsion order, the real period and the lattice's shape. None comes from the generators, the regulator
or the BSD value of Sha. The target and its orbit come from the generators only.
"""

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

import cypari2
import numpy as np
from numpy.typing import NDArray

from learn.cremona import Curve
from learn.torus import (
    Position,
    canonical_rank2,
    elliptic_log,
    orbit_rank1,
    orbit_rank2,
    to_circle,
    torsion_group,
)

pari = cypari2.Pari()
BOUNDARY = 1e-12
APS = pari('(E, P) -> my(a = ellan(E, P[#P])); vector(#P, i, a[P[i]])')
GEOMETRY = (
    'log conductor',
    'root number',
    'torsion order',
    'log real period',
    'two real components',
    'log |Im ω2/ω1|',
    'reduced Re τ',
    'reduced log Im τ',
)


@dataclass(frozen=True)
class Sample:
    """A curve ready for the model: inputs, the stated target, every equivalent target, and checks."""

    ap: NDArray[np.int16]
    check: float
    components: tuple[int, ...]
    geometry: NDArray[np.float64]
    label: str
    orbit: NDArray[np.float64]
    rank: int
    target: tuple[float, ...]


def primes(count: int) -> list[int]:
    """The first `count` primes."""
    return [int(p) for p in pari.primes(count)]


def reduced_tau(tau: complex) -> complex:
    """τ moved into the fundamental domain |Re τ| ≤ ½, |τ| ≥ 1 by SL₂(Z)."""
    tau = tau if tau.imag > 0 else -tau
    while True:
        # floor(x + ½), not banker's rounding, and a tolerance on |τ|: τ = e^(2πi/3) must not cycle
        tau -= math.floor(tau.real + 1 / 2)
        if abs(tau) >= 1 - BOUNDARY:
            return tau
        tau = -1 / tau


def point(p: tuple[Fraction, Fraction]) -> list[Any]:
    """A rational point as PARI reads it."""
    return [pari(p[0].numerator) / p[0].denominator, pari(p[1].numerator) / p[1].denominator]


def sample(curve: Curve, ps: list[int]) -> Sample:
    """Compute a rank-1 or rank-2 curve's sample; `ps` are the primes whose a_p are its L-side input."""
    e = pari.ellinit(list(curve.ainvs))
    w1, w2 = float(e.omega()[0]), complex(e.omega()[1])
    ap = np.array([int(a) for a in APS(e, ps)], dtype=np.int16)
    tau = w2 / w1
    red = reduced_tau(tau)
    geometry = np.array(
        [
            math.log(curve.conductor),
            int(pari.ellrootno(e)),
            math.prod(curve.torsion),
            math.log(w1),
            int(e.disc().sign() > 0),
            math.log(abs(tau.imag)),
            red.real,
            math.log(red.imag),
        ],
    )
    gens = [to_circle(complex(pari.ellpointtoz(e, point(g))), w1, w2) for g in curve.gens]
    tgens = [to_circle(complex(pari.ellpointtoz(e, point(g))), w1, w2) for g in curve.tgens]
    mine = [elliptic_log(curve.ainvs, (float(x), float(y))) for x, y in curve.gens + curve.tgens]
    check = max(
        min(abs(a[0] - b[0]) % 1.0, 1 - abs(a[0] - b[0]) % 1.0) + abs(a[1] - b[1])
        for a, b in zip(gens + tgens, mine, strict=True)
    )
    torsion = torsion_group(tgens, curve.torsion)
    target: tuple[Position, ...]
    if curve.rank == 1:
        (p,) = gens
        target = ((min(p[0], (1 - p[0]) % 1.0), p[1]),)
        orbit = orbit_rank1(p, torsion)[:, None]
    else:
        h = pari.ellheightmatrix(e, [point(g) for g in curve.gens])
        heights = np.array([[float(h[i, j]) for j in range(2)] for i in range(2)])
        target = canonical_rank2(heights, gens[0], gens[1])
        orbit = orbit_rank2(heights, gens[0], gens[1], torsion)
    return Sample(
        ap=ap,
        check=check,
        components=tuple(c for _, c in target),
        geometry=geometry,
        label=curve.label,
        orbit=orbit,
        rank=curve.rank,
        target=tuple(t for t, _ in target),
    )
