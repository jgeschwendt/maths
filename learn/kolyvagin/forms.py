"""Binary quadratic forms: the classes of a discriminant and one Heegner form per class.

A Heegner point of conductor ℓ on X0(N) is τ = (−B + √(Dℓ²))/2A for a primitive form [A, B, C] of discriminant
Dℓ² with N | A and B ≡ ℓβ (mod 2N), β² ≡ D (mod 4N) fixed once (Gross, "Heegner points on X0(N)", 1984, §1). Its
Γ0(N)-class depends only on the form's SL₂(Z)-class; the one with least A/N has the largest Im τ, so the fewest
terms of the q-series.
"""

import math
from itertools import count

type Form = tuple[int, int, int]


def reduce(form: Form) -> Form:
    """The reduced form of a positive definite form's class: |B| ≤ A ≤ C, B ≥ 0 when either bound is tight."""
    a, b, c = form
    d = b * b - 4 * a * c
    while True:
        if b > a or b <= -a:
            b = (b + a - 1) % (2 * a) - a + 1
            c = (b * b - d) // (4 * a)
        elif a > c or (a == c and b < 0):
            a, b, c = c, -b, a
        else:
            return a, b, c


def classes(d: int) -> list[Form]:
    """Every reduced primitive form of the negative discriminant d, one per class."""
    out = []
    for a in range(1, math.isqrt(-d // 3) + 1):
        for b in range(-a + 1, a + 1):
            c, r = divmod(b * b - d, 4 * a)
            if r == 0 and c >= a and not (a == c and b < 0) and math.gcd(a, b, c) == 1:
                out.append((a, b, c))
    return out


def beta(n: int, d: int) -> int:
    """The least β ≥ 0 with β² ≡ d (mod 4n); every prime of n splits in Q(√d), so one exists."""
    return next(b for b in range(2 * n + 1) if (b * b - d) % (4 * n) == 0)


def heegner_forms(n: int, d: int, ell: int) -> list[Form]:
    """One form [N·m, B, C] per class of discriminant d·ℓ², with B ≡ ℓβ (mod 2N) and m least, in class order."""
    disc = d * ell * ell
    wanted = {k: i for i, k in enumerate(classes(disc))}
    found: dict[int, Form] = {}
    b0 = ell * beta(n, d) % (2 * n)
    for m in count(1):
        a = n * m
        for b in range(b0 - 2 * n * ((b0 + a) // (2 * n)), a + 1, 2 * n):
            c, r = divmod(b * b - disc, 4 * a)
            if r == 0 and math.gcd(a, b, c) == 1:
                found.setdefault(wanted[reduce((a, b, c))], (a, b, c))
        if len(found) == len(wanted):
            return [found[i] for i in range(len(wanted))]
    raise AssertionError  # pragma: no cover
