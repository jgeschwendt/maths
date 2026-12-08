"""Linear algebra over F_p, small enough to do by enumeration: p ≤ 7 and at most three unknowns."""

from collections.abc import Callable, Sequence
from itertools import product

type Vector = tuple[int, ...]


def solutions(rows: Sequence[Sequence[int]], p: int) -> list[Vector]:
    """Every c in F_p^k with Σ c_j·row_j = row_k for each row (k coefficients, then the right-hand side)."""
    k = len(rows[0]) - 1
    return [
        c
        for c in product(range(p), repeat=k)
        if all((sum(a * b for a, b in zip(c, row, strict=False)) - row[k]) % p == 0 for row in rows)
    ]


def normalise(v: Vector, p: int) -> Vector | None:
    """The line through v, scaled so its first nonzero coordinate is 1; None for the zero vector."""
    first = next((a for a in v if a % p), None)
    if first is None:
        return None
    inverse = pow(first, -1, p)
    return tuple(a * inverse % p for a in v)


def kernel(member: Callable[[Vector], bool], p: int, k: int = 2) -> list[Vector]:
    """Every c in F_p^k that `member` accepts: the kernel of a map, given its membership test."""
    return [c for c in product(range(p), repeat=k) if member(c)]


def line(vectors: Sequence[Vector], p: int) -> Vector | None:
    """The single line a kernel of p elements spans; None when it is all of F_p² or only zero."""
    if len(vectors) != p:
        return None
    return next(n for v in vectors if (n := normalise(v, p)) is not None)
