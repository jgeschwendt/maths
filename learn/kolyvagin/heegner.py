"""Kolyvagin's derived class at a prime ℓ, as a line in E(Q)/p, and the line the localisation at ℓ predicts.

The Heegner point y_ℓ ∈ E(K_ℓ) of conductor ℓ is computed at every class of discriminant Dℓ², numerically, from the
q-series Σ a_n/n·qⁿ (the elliptic logarithm of the modular parametrisation; Manin constant 1 for the curves used).
Its x-coordinates are the roots of a polynomial g over Q, recognised from its coefficients; K_ℓ = Q(x, y) is then
exact, its automorphisms come from PARI, and σ is one of order ℓ + 1 (a generator of Gal(K_ℓ/K) when K has class
number 1). The derived point P_ℓ = Σ i·σⁱ(y_ℓ) is never formed over K_ℓ: it is reduced at primes 𝔮 of degree 1, where
σ permutes the roots of K_ℓ's polynomial, and each 𝔮 gives one linear equation over F_p for the x = aP + bQ with
P_ℓ ≡ x in E(K_ℓ)/p. Many primes fix (a, b) and check one another.
"""

import math
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from itertools import product
from typing import Any, cast

import cypari2

from kolyvagin import fp
from kolyvagin.forms import Form, heegner_forms

pari = cypari2.Pari()
pari.allocatemem(10**8, 8 * 10**9, silent=True)  # nfgaloisconj on K_ℓ of degree 2(ℓ + 1) outgrows the default stack

type Gen = Any

COEFFICIENTS = pari('(a) -> vector(#a, k, a[k]/k)')
FIELD = pari(
    """(E, g) -> my(L, U = poltomonic(g, &L), t = variable(U), Y = varhigher("Y"), x = t/L, r);
    r = rnfequation(U, Y^2 + (E.a1*x + E.a3)*Y - (x^3 + E.a2*x^2 + E.a4*x + E.a6), 1);
    [r[1], Mod(lift(r[2])/L, r[1]), Mod(variable(r[1]) - r[3]*lift(r[2]), r[1])]""",
)
GROUP = pari('(E) -> ellgroup(E, , 1)')
INVARIANTS = pari('(E) -> [E.c4, E.c6]')
POINT = pari(
    """(E, c, n, a, b, d) -> my(tau = (-b + sqrt(d))/(2*a), q = exp(2*Pi*I*tau), s = 0);
    forstep (k = n, 1, -1, s = (s + c[k])*q); ellztopoint(E, s)""",
)
RECOGNISE = pari(
    """(v, B) -> my(f = prod(i = 1, #v, 'x - v[i][1]));
    [vecmax(abs(imag(Vec(f)))), apply(c -> bestappr(real(c)), f), apply(c -> bestappr(real(c), B), f)]""",
)
SHA = pari('(E, R) -> lfun(E, 1, 1) / ellbsd(E) / ellheight(E, R)')
REDUCE = pari('(P, one, c) -> if (#P == 1 || denominator(P[1]) % c == 0, [0], [P[1]*one, P[2]*one])')


@dataclass(frozen=True)
class Field:
    """K_ℓ = Q[t]/(z) for E and ℓ, the Heegner point's coordinates in it, and the automorphisms of K_ℓ over Q."""

    automorphisms: Gen
    digits: int
    e: Gen
    ell: int
    x: Gen
    y: Gen
    z: Gen


type Image = tuple[int, int] | None  # a point of E(F_q) as (x, y), None the point at infinity


@dataclass(frozen=True)
class Shadow:
    """The derived point D_ℓ·y_ℓ at split primes q: its image in E(F_q) at a prime above each, and the trace check."""

    images: tuple[Image, ...]
    p: int
    primes: tuple[int, ...]
    traces_vanish: bool


@dataclass(frozen=True)
class Derived:
    """The derived class: every (a, b) with P_ℓ ≡ aP + bQ at each prime used, and the checks along the way."""

    primes: tuple[int, ...]
    rows: tuple[tuple[int, int, int], ...]
    solutions: tuple[fp.Vector, ...]
    traces_vanish: bool


def terms(form: Form, disc: int, digits: int) -> int:
    """Terms of the q-series for a tail below 10^−digits at τ = (−B + √disc)/2A."""
    return math.ceil(digits * math.log(10) / (2 * math.pi * math.sqrt(-disc) / (2 * form[0]))) + 10


def numeric_points(e: Gen, forms: Sequence[Form], disc: int, digits: int) -> list[Gen]:
    """The Heegner points φ(τ) for each form, at `digits` decimal digits."""
    n = [terms(f, disc, digits) for f in forms]
    old = pari.set_real_precision(digits)
    try:
        c = COEFFICIENTS(pari.ellan(e, max(n)))
        return [POINT(e, c, k, f[0], f[1], disc) for f, k in zip(forms, n, strict=True)]
    finally:
        pari.set_real_precision(old)


def recognise(points: Sequence[Gen], digits: int) -> Gen | None:
    """The polynomial Π (x − x_i) over Q, or None unless it is real and the same at 40 % precision as at 50 %."""
    old = pari.set_real_precision(digits)
    try:
        imag, g, g40 = RECOGNISE(points, pari(10) ** (digits * 2 // 5))
        real = imag < pari(10) ** (-digits // 2)
    finally:
        pari.set_real_precision(old)
    return g if real and g == g40 and bool(pari.polisirreducible(g)) else None


def field(e: Gen, n: int, d: int, ell: int, digits: int) -> Field:
    """K_ℓ exactly, recognised at `digits` digits or more.

    Precision grows by half until g is stable and K_ℓ/Q is Galois of degree 2(ℓ + 1).
    """
    forms = heegner_forms(n, d, ell)
    while True:
        g = recognise(numeric_points(e, forms, d * ell * ell, digits), digits)
        if g is not None and (found := galois(e, g, digits, ell)) is not None:
            return found
        digits += digits // 2


def galois(e: Gen, g: Gen, digits: int, ell: int) -> Field | None:
    """Q(x, y) for x a root of g and (x, y) on E, if it is Galois over Q of degree 2(ℓ + 1)."""
    z, x, y = FIELD(e, g)
    autos = pari.nfgaloisconj(z)
    good = len(autos) == 2 * (ell + 1) == int(pari.poldegree(z))
    return Field(automorphisms=autos, digits=digits, e=e, ell=ell, x=x, y=y, z=z) if good else None


def at(poly: Gen, root: Gen) -> Gen:
    """A rational polynomial (or polmod) evaluated at a root mod q; raises if q divides a denominator."""
    return pari.subst(pari.lift(poly), pari.variable(pari.lift(poly)), root)


def split_primes(f: Field, start: int, bad: int) -> Iterator[tuple[int, Gen]]:
    """Primes q ∤ bad above `start` that split completely in K_ℓ, each with K_ℓ's roots mod q."""
    degree = int(pari.poldegree(f.z))
    q = int(pari.nextprime(start))
    while True:
        if bad % q:
            roots = pari.polrootsmod(f.z, q)
            if len(roots) == degree:
                yield q, roots
        q = int(pari.nextprime(q + 1))


def generator(f: Field, roots: Gen, order: int) -> Gen:
    """An automorphism of order `order`, its order read from the permutation it makes of the roots mod q."""
    index = {str(r): i for i, r in enumerate(roots)}
    for s in f.automorphisms:
        image = [index[str(at(s, r))] for r in roots]
        i, n = 0, 1
        while image[i] != 0:
            i, n = image[i], n + 1
        if n == order:
            return s
    msg = f'no automorphism of order {order}'
    raise ValueError(msg)


def functional(eq: Gen, p: int) -> Callable[[Gen], int] | None:
    """A homomorphism E(F_q) → F_p with kernel pE(F_q), when E(F_q)'s p-part is cyclic and not trivial."""
    n, cyc, gens = (int(GROUP(eq)[0]), [int(c) for c in GROUP(eq)[1]], GROUP(eq)[2])
    k = 0
    while n % p ** (k + 1) == 0:
        k += 1
    if k == 0 or cyc[-1] % p == 0 < len(cyc) - 1:
        return None
    g = pari.ellmul(eq, gens[0], cyc[0] // p**k)

    def value(point: Gen) -> int:
        m = pari.ellmul(eq, point, n // p**k)
        return 0 if len(m) == 1 else int(pari.elllog(eq, m, g, p**k)) % p

    return value


def shadow(f: Field, p: int, count: int) -> Shadow:
    """The derived point D_ℓ·y_ℓ reduced at the first `count` split primes q where E(F_q)'s p-part is cyclic.

    Only E, K_ℓ and the Heegner point enter: no point of E(Q) is used.
    """
    images: list[Image] = []
    used: list[int] = []
    traces = True
    bad = int(pari.ellglobalred(f.e)[0]) * p
    sigma = generator(f, next(split_primes(f, 5, bad))[1], f.ell + 1)
    bad *= math.prod(int(pari.denominator(pari.content(pari.lift(a)))) for a in (f.x, f.y, f.z, sigma))
    for q, roots in split_primes(f, 5, bad):
        eq = pari.ellinit(f.e, q)
        if functional(eq, p) is None:
            continue
        rho, total, weighted = roots[0], pari([0]), pari([0])
        for i in range(f.ell + 1):
            point = [at(f.x, rho), at(f.y, rho)]
            total = pari.elladd(eq, total, point)
            weighted = pari.elladd(eq, weighted, pari.ellmul(eq, point, i))
            rho = at(sigma, rho)
        traces = traces and len(total) == 1
        images.append(None if len(weighted) == 1 else (int(pari.lift(weighted[0])), int(pari.lift(weighted[1]))))
        used.append(q)
        if len(used) == count:
            return Shadow(images=tuple(images), p=p, primes=tuple(used), traces_vanish=traces)
    raise AssertionError  # pragma: no cover


def lift(image: Image, q: int) -> Gen:
    """A shadow's image as a point of E(F_q)."""
    return pari([0]) if image is None else pari([pari.Mod(image[0], q), pari.Mod(image[1], q)])


def derived(f: Field, basis: Sequence[Gen], p: int, count: int) -> Derived:
    """The derived class from `count` split primes with a cyclic p-part: rows (P, Q, P_ℓ) under each functional."""
    s = shadow(f, p, count)
    rows: list[tuple[int, int, int]] = []
    for q, image in zip(s.primes, s.images, strict=True):
        value = cast('Callable[[Gen], int]', functional(pari.ellinit(f.e, q), p))  # shadow kept only q where it is
        one = pari.Mod(1, q)
        rows.append((value(REDUCE(basis[0], one, q)), value(REDUCE(basis[1], one, q)), value(lift(image, q))))
    return Derived(
        primes=s.primes,
        rows=tuple(rows),
        solutions=tuple(fp.solutions(rows, p)),
        traces_vanish=s.traces_vanish,
    )


def divisible(ef: Gen, p: int) -> Callable[[Gen], bool]:
    """Whether a point of E(F) lies in pE(F).

    By the functional when E(F)'s p-part is cyclic, else by listing pA for A the p-part (small here: p = 2 and F of
    order ℓ²).
    """
    value = functional(ef, p)
    if value is not None:
        return lambda point: value(point) == 0
    n, _, gens = GROUP(ef)
    pk = 1
    while int(n) % (pk * p) == 0:
        pk *= p
    a = [pari.ellmul(ef, g, int(n) // pk) for g in gens]
    multiples = set()
    for c in product(*(range(int(pari.ellorder(ef, g))) for g in a)):
        s = pari([0])
        for ci, g in zip(c, a, strict=True):
            s = pari.elladd(ef, s, pari.ellmul(ef, g, ci * p))
        multiples.add(str(s))
    return lambda point: str(pari.ellmul(ef, point, int(n) // pk)) in multiples


def local_kernel(e: Gen, basis: Sequence[Gen], p: int, ell: int) -> list[fp.Vector]:
    """The (a, b) with aP + bQ ∈ pE(K_λ), λ the prime of K above the inert ℓ: the kernel of E(Q)/p → E(F_ℓ²)/p.

    For odd p, E(F_ℓ²)/p splits by Frobenius into E(F_ℓ)/p ⊕ E^D(F_ℓ)/p and E(Q) lands in the first, so F_ℓ is
    enough; for p = 2 the residue field F_ℓ² itself is used.
    """
    one = pari.Mod(1, ell) if p % 2 else pari(f'ffgen([{ell}, 2])^0')
    ef = pari.ellinit(e, one)
    member = divisible(ef, p)
    points = [REDUCE(b, one, ell) for b in basis]
    return fp.kernel(
        lambda c: member(pari.elladd(ef, pari.ellmul(ef, points[0], c[0]), pari.ellmul(ef, points[1], c[1]))),
        p,
    )


def twist_divisible(twist: Gen, r: Gen, p: int, ell: int) -> bool:
    """Whether the generator R of E^D(Q) lies in pE^D(F_ℓ): then E(K)/p → E(K_λ)/p cannot have rank 2."""
    return divisible(pari.ellinit(twist, ell), p)(REDUCE(r, pari.Mod(1, ell), ell))


def twist_generator(e: Gen, d: int) -> tuple[Gen, Gen, int]:
    """E^D's minimal model, a point generating E^D(Q) modulo torsion at every prime below 100, and the analytic rank."""
    c4, c6 = INVARIANTS(e)
    short = pari.ellinit([-27 * c4 * d**2, -54 * c6 * d**3])
    twist = pari.ellminimalmodel(short)
    found = pari.ellrank(twist)[3]
    points = found if len(found) else [pari.ellheegner(twist)]
    return twist, pari.ellsaturation(twist, points, 100)[0], int(pari.ellanalyticrank(twist)[0])


def twist_sha(twist: Gen, r: Gen) -> int:
    """|Sha(E^D)| as BSD predicts it at analytic rank 1, R generating E^D(Q): L′(E^D, 1) / (ellbsd · ĥ(R)), rounded."""
    return round(float(SHA(twist, r)))
