"""Cremona's allgens table, and the train/test split by isogeny class and quadratic-twist family.

A line is `N CLASS NUMBER [a1,a2,a3,a4,a6] RANK [TORSION] GENS TGENS` (ecdata's docs/file-format.txt, item 3):
the rank's generators of infinite order first, then one generator per torsion factor, each `[X:Y:Z]`, the
point (X/Z, Y/Z). The downloaded files are data: parsed here, never executed.
"""

import hashlib
import re
from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction

type Point = tuple[Fraction, Fraction]

LINE = re.compile(
    r'^(?P<n>\d+) (?P<cls>[a-z]+) (?P<num>\d+) \[(?P<a>[-\d,]+)\] (?P<rank>\d+) \[(?P<tor>[\d,]*)\](?P<pts>.*)$',
)
POINT = re.compile(r'\[(-?\d+):(-?\d+):(\d+)\]')
TEST_SHARE = 5


@dataclass(frozen=True)
class Curve:
    """One curve of the table: its label, minimal model, rank, torsion and generators."""

    ainvs: tuple[int, int, int, int, int]
    conductor: int
    gens: tuple[Point, ...]
    label: str
    number: int
    rank: int
    tgens: tuple[Point, ...]
    torsion: tuple[int, ...]

    @property
    def isogeny_class(self) -> str:
        """The class label, `389a`."""
        return self.label.rstrip('0123456789')


def parse(line: str) -> Curve:
    """One allgens line as a curve; a line not in the format raises."""
    match = LINE.match(line.strip())
    if not match:
        msg = f'not an allgens line: {line!r}'
        raise ValueError(msg)
    a1, a2, a3, a4, a6 = (int(a) for a in match['a'].split(','))
    torsion = tuple(int(t) for t in match['tor'].split(',') if t)
    points = [(Fraction(int(x), int(z)), Fraction(int(y), int(z))) for x, y, z in POINT.findall(match['pts'])]
    rank = int(match['rank'])
    if len(points) != rank + len(torsion):
        msg = f'{len(points)} points for rank {rank} and torsion {torsion}: {line!r}'
        raise ValueError(msg)
    return Curve(
        ainvs=(a1, a2, a3, a4, a6),
        conductor=int(match['n']),
        gens=tuple(points[:rank]),
        label=f'{match["n"]}{match["cls"]}{match["num"]}',
        number=int(match['num']),
        rank=rank,
        tgens=tuple(points[rank:]),
        torsion=torsion,
    )


def on_curve(ainvs: tuple[int, int, int, int, int], point: Point) -> bool:
    """Whether y² + a1·xy + a3·y = x³ + a2·x² + a4·x + a6 holds at the point."""
    a1, a2, a3, a4, a6 = ainvs
    x, y = point
    return y * y + a1 * x * y + a3 * y == x**3 + a2 * x * x + a4 * x + a6


def j_invariant(ainvs: tuple[int, int, int, int, int]) -> Fraction:
    """J = c4³/Δ, exact: two curves over Q with one j ≠ 0, 1728 are quadratic twists of each other."""
    a1, a2, a3, a4, a6 = ainvs
    b2, b4, b6 = a1 * a1 + 4 * a2, 2 * a4 + a1 * a3, a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    c4 = b2 * b2 - 24 * b4
    disc = -b2 * b2 * b8 - 8 * b4**3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
    return Fraction(c4**3, disc)


def families(curves: Iterable[Curve]) -> dict[str, str]:
    """Each isogeny class's family: classes joined whenever any curves of theirs share a j-invariant.

    A quadratic twist keeps j and an isogeny keeps the class, so a family is closed under both: no
    twist or isogeny links two families. j = 0 and 1728 gather their sextic and quartic twists too. The
    family is named by its least class label in (conductor, letters) order.
    """
    parent: dict[str, str] = {}

    def root(c: str) -> str:
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    first: dict[Fraction, str] = {}
    for curve in curves:
        cls = curve.isogeny_class
        parent.setdefault(cls, cls)
        j = j_invariant(curve.ainvs)
        other = first.setdefault(j, cls)
        a, b = sorted((root(cls), root(other)), key=order)
        parent[b] = a
    return {cls: root(cls) for cls in parent}


def order(cls: str) -> tuple[int, int, str]:
    """A class label's place: by conductor, then by letter code, shorter first (`z` before `ba`)."""
    letters = cls.lstrip('0123456789')
    return int(cls[: len(cls) - len(letters)]), len(letters), letters


def is_test(family: str) -> bool:
    """One family in five is held out, by a hash of its name: fixed, and blind to anything learned."""
    return int(hashlib.sha256(family.encode()).hexdigest()[:8], 16) % TEST_SHARE == 0
