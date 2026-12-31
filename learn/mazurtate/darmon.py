"""Darmon's refined conjecture for Heegner points at S = ℓ₁ℓ₂, mod p, on rank-2 curves: both sides and their scale.

E/Q has rank 2 with basis (P, Q), K = Q(√D) has class number 1 and units ±1, every prime of N splits in K, and E^D
has rank 1 with generator R, carried into E(K); so E(K) has rank 3 and A = ⟨P, Q, R⟩ has index iA in E(K) modulo
torsion, a power of 2, and m = ∏_{q | N} c_q(E) is E's Tamagawa product (`World`). At a prime ℓ inert in K with
p | ℓ + 1 and p ∤ a_ℓ (non-Kolyvagin), Gal(K_ℓ/K) is cyclic of order ℓ + 1 and has one quotient of order p, the
Galois group of a field L of degree 2p over Q. A prime π = (u + v√D)/2 of K whose image in F_ℓ²^× is not a p-th
power gives σ = Artin(π), a generator of Gal(L/K) (`artin`).

Darmon, "A refined conjecture of Mazur–Tate type for Heegner points", Invent. Math. 110 (1992), Conj. 2.3 with the
regulator (2) of §2.1, at S = ℓ₁ℓ₂ with v_p(ℓ_i + 1) = 1: the leading term θ′ = A·A^ω lies in E(K_S)^{⊗2} ⊗ I^{r−1},
r = 3, and its class in I²/I³ is a constant times the regulator R_S built from the Mazur–Tate pairing ⟨,⟩_S. Here,
with Gal(K_S/K)/p = ⟨σ₁⟩ × ⟨σ₂⟩ and x_i = σ_i − 1, every Heegner trace to K vanishing (a_ℓ y_K, y_K of finite order
mod p here), and the pairing alternating to 0 on E(Q) × E(Q) and on E^D(Q) × E^D(Q), the statement mod p becomes

    (Z₁′x₁ + Z₂′x₂)^{⊗2} = F·Ш·(N₂W₁x₁ + N₁W₂x₂)^{⊗2} / (N₁N₂)    in Sym²(E(K)/p) ⊗ ⟨x₁, x₂⟩,

Z_i′ the degree-1 coefficients of A at S, N_i = #E(F_ℓ_i²) (prime to p since p ∤ a_ℓ), W_i = ⟨Q, N_iR⟩_ℓ_i·P −
⟨P, N_iR⟩_ℓ_i·Q with the pairing's values in Z/p through σ_i, and F a constant. The derivation in `registered.json`
put F = ±1/iA², from Darmon's integral bases (A against E(K)), and his J_S carries the Tamagawa factors
∏_{v | N} c_v(E/K) = m² (each q | N splits in K), which the derivation had set to 1: the prediction here is
F = m²/iA². Every F in `registered.json` was fixed on a pairing whose d(T) was the generator of the denominator
ideal itself, d(T)², so every cross-ratio was squared, every pairing log doubled and every F measured a quarter of
its value here; each registered value is read times `SQUARED`. So read, the `scale` cases' surviving H2 is 1/iA² and
`tamagawa`'s H_m2 is m²/iA².

The class side. Z_i′ is not computed in K_S, whose p × p subfield was not recognised at 1021 digits. Gross's norm
relation, Tr_{K_S/K_ℓ₁} y_S = a_ℓ₂·y_ℓ₁, assumed here and not checked, gives Z₁′ = a_ℓ₂·Z_ℓ₁ and Z₂′ = a_ℓ₁·Z_ℓ₂, where
Z_ℓ = Σ_k k·σ^k y_L is Kolyvagin's derived class at one prime, y_L the trace of the Heegner point of conductor ℓ to
L (`leg`). The Heegner points φ(τ) are summed per coset of the index-p subgroup of Pic(O_ℓ), the coset of class c
read from c^{(ℓ+1)/p}, and Shimura reciprocity (σ_a sends class c to a⁻¹c) labels the coset of π^{−k} as σ^k y_L.
L = Q(x, y) is recognised exactly; σ is the automorphism carrying the coset 0 to the coset 1 in the complex
embedding; Z_ℓ is reduced at primes q split in L with p | #E(F_q), each homomorphism E(F_q) → F_p that kills
pE(F_q) giving one equation over F_p for Z_ℓ = aP + bQ + cR in E(K)/p, and many q fix (a, b, c) and check one
another: one homomorphism where E(F_q)'s p-part is cyclic, a basis of them where it is not, as at every ordinary q
of a curve with CM by Z[ω] at p ≡ 11 mod 12 (`functionals`). Valid when the trace Σ σ^k y_L is
0 at every q and the solution is unique with c = 0.

The pairing side is Portillo-Bobadilla's cross-ratio over K at the inert ℓ (arXiv:1709.01204, (18)): ⟨x, mR⟩ from
d(P′ + x)·d(P′ + mR)/(d(P′)·d(P′ + x + mR)), d(T)² a generator of the denominator ideal of x(T), d(T) its square
root in K, into the order-p part of F_ℓ²^×, m the order of R mod ℓ; each of ⟨P, mR⟩, ⟨Q, mR⟩, ⟨P + Q, mR⟩ is the
modal value over the first seven auxiliary points P′ that keep it defined, accepted when each mode is a strict
majority and the modes are additive. A three-point version disagreed about one time in six.

Single primes (`census`): the same class and pairing at one ℓ give Z_ℓ against the line ker(x ↦ ⟨x, R⟩_ℓ), which W
spans; the prediction is that Z_ℓ lies on it, both 0 together. The cases are those `registered.json` fixed on
2026-12-09 for a run on the full ring class field, with its CPU cap per case; computed here on L instead, which is
the same class mod p.

`python -m mazurtate.darmon --out <dir> --cache <dir>` writes `darmon.json`; each (curve, D, p, ℓ, π) computes its
class side in its own process under a CPU limit and caches it, so a stopped run resumes; its pairing side, cached
apart, is served only under the digest of the code that computed it (`spawn`).
"""

import argparse
import hashlib
import itertools
import json
import math
import resource
import subprocess
import sys
import time
from collections import Counter
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from pathlib import Path
from typing import Any

from kolyvagin import fp, heegner
from kolyvagin.forms import heegner_forms
from kolyvagin.heegner import Gen, pari

LEARN = Path(__file__).parent.parent
REGISTERED = Path(__file__).parent / 'registered.json'
# everything a leg's pairing side reads: this module, those it imports from learn/, the cases and the pinned PARI
SOURCES = (
    'kolyvagin/__init__.py',
    'kolyvagin/forms.py',
    'kolyvagin/fp.py',
    'kolyvagin/heegner.py',
    'mazurtate/__init__.py',
    'mazurtate/darmon.py',
    'mazurtate/registered.json',
    'uv.lock',
)
CODE = hashlib.sha256(
    json.dumps([[s, hashlib.sha256((LEARN / s).read_bytes()).hexdigest()] for s in SOURCES]).encode()
).hexdigest()
AUX = sorted(
    ([a, b] for a in range(-4, 5) for b in range(-4, 5) if (a, b) != (0, 0)), key=lambda c: (c[0] ** 2 + c[1] ** 2, c)
)
# CPU seconds on the class side per leg of a two-prime case, inside one 30-minute run-loaded slot
CAP = 1500
# registered, and not one of the results: why each is left out
NOT_RUN = {
    'a1': 'retried as g1 of cm2 under a larger cap; the same legs',
    'c5': 'over the CPU cap when the cases were first run (563a1, D = -43, l = 131)',
    'e2': 'its l = 89 leg over the CPU cap; its l = 409 leg never run',
    'f3': 'never run: l = 307 at p = 11',
    'f4': 'never run: l = 307 at p = 11',
}
DIGITS = 60
HELPERS = 7
QMAX = 10**7  # rows gives up past this prime; the largest any computed leg needed was 687 061
ROWS = 40
RUNAWAY = 3000
TIGHT = 1e-6  # σ's root and image: nearer than this, and than this times the runner-up
COEFFICIENTS = ('x1^2', 'x2^2', 'x1x2')
# every F registered.json names was fixed on a pairing that squared each cross-ratio, a quarter of F as measured here
SQUARED = 4
SETS = ('apart', 'same', 'scale', 'cm', 'cm2', 'tamagawa')  # registered.json's two-prime sets, in the order fixed

type Matrix = tuple[tuple[int, int], tuple[int, int]]
type Vec = tuple[int, int]
type Leg = dict[str, Any]
type Prime = tuple[int, int, int]
type Job = tuple[str, int, int, int, Prime]  # curve, D, p, ℓ, π as (q, u, v)


def gp(source: str) -> Gen:
    """A GP expression written over several lines, read as one."""
    return pari(' '.join(source.split()))


SETUP = gp("""(E, d) -> my(s = ellinit([-27*E.c4*d^2, -54*E.c6*d^3]), v, m, found, R, x, y);
    m = ellminimalmodel(s, &v); found = ellrank(m)[4];
    R = ellchangepointinv(ellsaturation(m, if(#found, found, [ellheegner(m)]), 100)[1], v);
    x = (R[1]/d - 3*E.b2)/36; y = (Mod(R[2]/d^2*t, t^2 - d)/108 - E.a1*x - E.a3)/2;
    if(!ellisoncurve(E, [x, y]), error("twist map")); [bnfinit(t^2 - d, 1), [x, y]]""")
# d(T): a square root in K of ±g, g a generator of x(T)'s denominator ideal, units ±1; not by halving idealfactor's
# exponents, which factors norms of 10⁵ digits
gp("""darmon_d(bnf, T) = my(nf = bnf.nf, g = bnfisprincipal(bnf, idealinv(nf, idealadd(nf, 1, lift(T[1]))), 5), r);
    if(g[1] != vector(#g[1])~, error("not principal")); g = nfbasistoalg(nf, nffactorback(nf, g[2]));
    r = concat(nfroots(nf, 'x^2 - g), nfroots(nf, 'x^2 + g));
    if(!#r, error("denominator ideal not a square: ", g)); Mod(lift(r[1]), nf.pol)""")
gp("""darmon_value(E, bnf, pr, modpr, ell, p, Pp, X, Y) = my(nf = bnf.nf, A = elladd(E, Pp, X),
    B = elladd(E, Pp, Y), C = elladd(E, A, Y), c);
    if(Pp == [0] || A == [0] || B == [0] || C == [0], return(0));
    c = darmon_d(bnf, A) * darmon_d(bnf, B) / (darmon_d(bnf, Pp) * darmon_d(bnf, C));
    if(nfeltval(nf, c, pr) != 0, return(0)); nfmodpr(nf, c, modpr)^((ell^2 - 1)/p)""")
PAIRING = gp("""(E, bnf, R, P, Q, ell, p, aux, k, pi) -> my(nf = bnf.nf, pr = idealprimedec(nf, ell)[1],
    modpr = nfmodprinit(nf, pr), m = 1, Y = R, g, w, out = vector(3, i, List()), X = [P, Q, elladd(E, P, Q)]);
    while(Y != [0] && nfeltval(nf, lift(Y[1]), pr) >= 0, m++; Y = elladd(E, Y, R));
    w = nfmodpr(nf, pi, modpr)^((ell^2 - 1)/p); g = ffprimroot(w)^((ell^2 - 1)/p);
    foreach(aux, c, my(Pp = elladd(E, ellmul(E, P, c[1]), ellmul(E, Q, c[2])));
      for(i = 1, 3, if(#out[i] < k, my(v = darmon_value(E, bnf, pr, modpr, ell, p, Pp, X[i], Y));
        if(v, listput(out[i], if(v == 1, 0, fflog(v, g, p)))))));
    [m, apply(Vec, out), if(w == 1, 0, fflog(w, g, p)), pr.f]""")
PIPART = gp("""(bnf, ell, p, pi) -> my(nf = bnf.nf, modpr = nfmodprinit(nf, idealprimedec(nf, ell)[1]));
    nfmodpr(nf, pi, modpr)^((ell^2 - 1)/p) != 1""")
ZSUM = gp("""(c, n, a, b, d) -> my(tau = (-b + sqrt(d))/(2*a), q = exp(2*Pi*I*tau), s = 0);
    forstep(k = n, 1, -1, s = (s + c[k])*q); s""")
KEY = pari('(f, m) -> my(g = qfbred(qfbpow(f, m))); [component(g, 1), component(g, 2), component(g, 3)]')
# V = (d₁/p)·E(F_q) inside E[p], spanned by the images of ellgroup's generators: a basis of V, and a map from each
# point of V, by its printed form, to its coordinates
SPAN = gp("""(eq, p, k, gens) -> my(b = List(), m = Map(), v, seen);
    for(i = 1, #gens, v = ellmul(eq, gens[i], k); seen = (v == [0]);
      if(!seen && #b == 1, for(s = 1, p - 1, if(ellmul(eq, b[1], s) == v, seen = 1)));
      if(!seen && #b < 2, listput(b, v)));
    forvec(c = vector(#b, i, [0, p - 1]), my(t = [0]);
      for(i = 1, #b, t = elladd(eq, t, ellmul(eq, b[i], c[i]))); mapput(m, Str(t), c));
    [m, #b]""")
COORDINATES = pari('(m, eq, X, k) -> mapget(m, Str(ellmul(eq, X, k)))')
HALVES = gp("""(E, B) -> my(t = elltors(E), T = [[0]], n = 0);
    for(i = 1, #t[3], my(g = t[3][i]);
      T = concat(vector(t[2][i], k, apply(a -> elladd(E, a, ellmul(E, g, k - 1)), T))));
    forvec(c = vector(#B, i, [0, 1]), my(s = [0]); for(i = 1, #B, s = elladd(E, s, ellmul(E, B[i], c[i])));
      n += vecsum(apply(a -> ellisdivisible(E, elladd(E, s, a), 2), T)) > 0); n""")
REDBEST = gp("""(z, x, y) -> my(r = polredbest(z, 1), z2 = r[1], a = lift(r[2]), v = variable(z));
    [z2, Mod(subst(lift(x), v, a), z2), Mod(subst(lift(y), v, a), z2)]""")


@dataclass(frozen=True)
class World:
    """E over K = Q(√D): the basis, R in E(K), iA in E(K)/torsion, Ш(E/K), and the Tamagawa products of E^D and E."""

    basis: tuple[Gen, Gen]
    bnf: Gen
    c_tw: int
    conductor: int
    d: int
    e: Gen
    index: int
    r: Gen
    sha: int
    tamagawa: int


@cache
def registered() -> dict[str, Any]:
    """The cases, rules and chance estimates, as fixed before computing; copied from the case files."""
    out: dict[str, Any] = json.loads(REGISTERED.read_text())
    return out


@cache
def world(label: str, d: int) -> World:
    """E over Q(√d), its invariants computed once: R from E^D's generator, iA by 2-division, m by `ellglobalred`."""
    info = registered()['curves'][label]
    e = pari.ellinit(info['ainvs'])
    bnf, r = SETUP(e, d)
    basis = (pari(info['basis'][0]), pari(info['basis'][1]))
    twist, generator, _ = heegner.twist_generator(e, d)
    lead = pari.lfun(e, 1, 2) / 2 / pari.ellbsd(e) / pari.matdet(pari.ellheightmatrix(e, list(basis)))
    return World(
        basis=basis,
        bnf=bnf,
        c_tw=int(pari.ellglobalred(twist)[2]),
        conductor=info['conductor'],
        d=d,
        e=e,
        # 2E(K) ⊂ A + torsion, so E(K)/(A + torsion) ≅ the combinations of P, Q, R that halve up to torsion
        index=int(HALVES(pari.ellinit(info['ainvs'], bnf), [*basis, r])),
        r=r,
        sha=round(float(lead)) * heegner.twist_sha(twist, generator),
        tamagawa=int(pari.ellglobalred(e)[2]),
    )


def pi(d: int, u: int, v: int) -> Gen:
    """(u + v√d)/2 as an element of K."""
    return pari.Mod(pari(f'({u} + {v}*t)/2'), pari(f't^2 - ({d})'))


def artin(w: World, ell: int, p: int, off: int = 1) -> Prime:
    """(q, u, v): the first prime π = (u + v√D)/2 of K, of norm q, not a p-th power mod ℓ and a p-th power mod `off`.

    q runs from 3 past the primes dividing N·p·ℓ·off·D; off = 1 asks nothing of a second prime.
    """
    bad = w.conductor * p * ell * off * -w.d
    q = 2
    while True:
        q = int(pari.nextprime(q + 1))
        if bad % q and pari.kronecker(w.d, q) == 1:
            v = next(v for v in itertools.count(1) if math.isqrt(4 * q + w.d * v * v) ** 2 == 4 * q + w.d * v * v)
            u = math.isqrt(4 * q + w.d * v * v)
            on = bool(PIPART(w.bnf, ell, p, pi(w.d, u, v)))
            if on and (off == 1 or not bool(PIPART(w.bnf, off, p, pi(w.d, u, v)))):
                return q, u, v


def ideal_form(q: int, u: int, v: int, d: int, ell: int) -> Gen:
    """The form (q, B, C) of discriminant dℓ² of the O_ℓ-ideal of π = (u + v√d)/2 above q."""
    disc = d * ell * ell
    b = ell * (-u * pow(v, -1, q)) % q
    b += q * ((b - disc) % 2)
    b -= 2 * q * (b > q)
    return pari.Qfb(q, b, (b * b - disc) // (4 * q))


@dataclass(frozen=True)
class Layer:
    """L = Q[t]/(z), y_L = (x, y) in it, L's automorphisms, and the p labelled complex points σ^k y_L."""

    autos: Gen
    digits: int
    points: dict[int, Gen]
    x: Gen
    y: Gen
    z: Gen


def field(w: World, ell: int, p: int, labels: dict[str, int]) -> Layer:
    """L exactly, with y_L's coordinates in it, its automorphisms and the p labelled complex points σ^k y_L.

    Precision grows by half from 60 digits until L is recognised and Galois of degree 2p over Q.
    """
    forms = heegner_forms(w.conductor, w.d, ell)
    disc = w.d * ell * ell
    digits = DIGITS
    while digits <= RUNAWAY:
        old = pari.set_real_precision(digits)
        try:
            n = [heegner.terms(f, disc, digits) for f in forms]
            c = heegner.COEFFICIENTS(pari.ellan(w.e, max(n)))
            sums: dict[int, Gen] = {}
            for f, k in zip(forms, n, strict=True):
                at = labels[str(KEY(pari.Qfb(*f), (ell + 1) // p))]
                sums[at] = sums.get(at, 0) + ZSUM(c, k, f[0], f[1], disc)
            points = {at: pari.ellztopoint(w.e, z) for at, z in sums.items()}
        finally:
            pari.set_real_precision(old)
        g = heegner.recognise([points[k] for k in range(p)], digits)
        if g is not None and (exact := galois(w, g, p)) is not None:
            autos, x, y, z = exact
            return Layer(autos=autos, digits=digits, points=points, x=x, y=y, z=z)
        digits += digits // 2
    msg = f'L not recognised below {RUNAWAY} digits'
    raise RuntimeError(msg)


def galois(w: World, g: Gen, p: int) -> tuple[Gen, Gen, Gen, Gen] | None:
    """L's automorphisms, x and y in L = Q(x, y), x a root of g, and L's polynomial, if L/Q is Galois of degree 2p."""
    z, x, y = REDBEST(*heegner.FIELD(w.e, g))
    autos = pari.nfgaloisconj(z)
    return (autos, x, y, z) if len(autos) == 2 * p == int(pari.poldegree(z)) else None


def identify(f: Layer) -> Gen:
    """σ: the automorphism carrying the root nearest σ⁰y_L to the one nearest σ¹y_L, each by a wide margin."""
    old = pari.set_real_precision(2 * f.digits + 50)
    try:
        var = pari.variable(f.z)

        def ev(a: Gen, th: Gen) -> Gen:
            return pari.subst(pari.lift(a), var, th)

        def dist(th: Gen, pt: Gen) -> float:
            return float(abs(ev(f.x, th) - pt[0]) / (1 + abs(pt[0])) + abs(ev(f.y, th) - pt[1]) / (1 + abs(pt[1])))

        base = sorted(pari.polroots(f.z), key=lambda r: dist(r, f.points[0]))
        image = sorted(f.autos, key=lambda s: dist(ev(s, base[0]), f.points[1]))
        near, runner = dist(base[0], f.points[0]), dist(base[1], f.points[0])
        moved, other = dist(ev(image[0], base[0]), f.points[1]), dist(ev(image[1], base[0]), f.points[1])
    finally:
        pari.set_real_precision(old)
    if not (max(near, moved) < TIGHT and near < TIGHT * runner and moved < TIGHT * other):
        msg = f'sigma not identified: {near}, {runner}, {moved}, {other}'
        raise ValueError(msg)
    return image[0]


def functionals(eq: Gen, p: int) -> list[Callable[[Gen], int]]:
    """Homomorphisms E(F_q) → F_p killing pE(F_q), at q with p | #E(F_q), spanning all of them.

    heegner.functional's one where the p-part is cyclic; where it is not, X ↦ each coordinate of (d₁/p)·X in a basis
    of that span V ⊂ E[p], d₁ the exponent (V = E[p] when the p-part is (Z/p^a)², as with CM and p inert).
    """
    one = heegner.functional(eq, p)
    if one is not None:
        return [one]
    d1 = int(heegner.GROUP(eq)[1][0])
    table, dim = SPAN(eq, p, d1 // p, heegner.GROUP(eq)[2])

    def coordinate(i: int) -> Callable[[Gen], int]:
        return lambda point: int(COORDINATES(table, eq, point, d1 // p)[i])

    return [coordinate(i) for i in range(int(dim))]


def rows(w: World, f: Layer, sigma: Gen, p: int) -> list[dict[str, Any]]:
    """The first `ROWS` rows at primes q < `QMAX` split in L with p | #E(F_q): λ_q of P, Q, R and of σ^k y_L, k < p."""
    z, x, y = f.z, f.x, f.y
    w2 = pari('varhigher("Wsqd")')  # made after FIELD's Y, so it outranks it
    sqrt_d = pari.Mod(pari.lift(pari.nfroots(z, w2**2 - w.d)[0]), z)
    xr, yr = (pari.lift(c) for c in w.r)
    y0, y1 = pari.polcoef(yr, 0), pari.polcoef(yr, 1)
    bad = w.conductor * p * math.prod(int(pari.denominator(pari.content(pari.lift(a)))) for a in (x, y, sigma, sqrt_d))
    bad *= math.prod(int(pari.denominator(c)) for c in (xr, y0, y1))
    degree = int(pari.poldegree(z))
    out: list[dict[str, Any]] = []
    q = 5
    while len(out) < ROWS:
        q = int(pari.nextprime(q + 1))
        if q > QMAX:
            msg = f'{len(out)} of {ROWS} rows below q = {QMAX}'
            raise RuntimeError(msg)
        if bad % q == 0 or (q + 1 - int(pari.ellap(w.e, q))) % p:
            continue
        roots = pari.polrootsmod(z, q)
        if len(roots) != degree:
            continue
        for value in functionals(pari.ellinit(w.e, q), p):
            rho, lam = roots[0], []
            for _ in range(p):
                lam.append(value(pari([heegner.at(x, rho), heegner.at(y, rho)])))
                rho = heegner.at(sigma, rho)
            one = pari.Mod(1, q)
            rq = pari([xr * one, y0 * one + y1 * heegner.at(sqrt_d, roots[0])])
            values = [value(heegner.REDUCE(b, one, q)) for b in w.basis] + [value(rq)]
            out.append({'P': values[0], 'Q': values[1], 'R': values[2], 'lam': lam, 'q': q})
    return out[:ROWS]


def pairing(w: World, ell: int, p: int, prime: Prime) -> dict[str, Any]:
    """⟨P, mR⟩, ⟨Q, mR⟩, ⟨P + Q, mR⟩ by their modal values over seven auxiliary points, in log base π's p-part."""
    m, found, e_pi, f = PAIRING(w.e, w.bnf, w.r, *w.basis, ell, p, pari(AUX), HELPERS, pi(w.d, *prime[1:]))
    modes, shares = [], []
    for values in found:
        top = Counter(int(v) % p for v in values).most_common(1)
        modes.append(top[0][0] if top else 0)
        shares.append([top[0][1] if top else 0, len(values)])
    return {
        'additive': (modes[0] + modes[1] - modes[2]) % p == 0,
        'e_pi': int(e_pi),
        'inert': int(f) == 2,  # noqa: PLR2004 — the residue degree of ℓ in K
        'm': int(m),
        'majority': all(2 * a > b for a, b in shares),
        'modes': modes,
        'n': (ell + 1) ** 2 - int(pari.ellap(w.e, ell)) ** 2,
        'shares': shares,
    }


def leg(job: Job, cap: int = 0) -> Leg:
    """One prime (curve, D, p, ℓ, π) of a case, its class side: the rows on L, π fixing σ; no pairing.

    With `cap`, the class side runs under a CPU limit of `cap` seconds, as the census registered it: E^D's generator
    and iA are computed before the limit is set.
    """
    label, d, p, ell, prime = job
    w = world(label, d)
    start = time.process_time()
    if cap:
        resource.setrlimit(resource.RLIMIT_CPU, (math.ceil(start) + cap, math.ceil(start) + cap + 5))
    f = ideal_form(*prime, w.d, ell)
    labels = {str(KEY(pari.qfbpow(f, -k), (ell + 1) // p)): k for k in range(p)}
    layer = field(w, ell, p, labels)
    return {
        'digits': layer.digits,
        'rows': rows(w, layer, identify(layer), p),
        'seconds': round(time.process_time() - start, 1),
    }


def key(label: str, d: int, p: int, ell: int, prime: Prime) -> str:
    """A leg's cache name."""
    return f'{label}_{-d}_{p}_{ell}_{prime[0]}'


def spawn(job: Job, cache_dir: Path, cap: int) -> Leg:
    """A leg, each side cached apart and computed, if not, in a child: the class side under `cap` CPU seconds.

    The class side, `key`.json, hours of CPU over every leg, is read by name, so a change to its code clears the cache
    by hand. The pairing side, `key`.pairing.json, half an hour, is served only under `CODE`, the digest of the code
    it was computed by, and computed again under any other; a child that fails at it stops the run. A class child that
    hits the limit is recorded as {'cap': cap}, with no pairing; a later run with a larger cap tries it again.
    """
    path = cache_dir / f'{key(*job)}.json'
    side = path.with_suffix('.pairing.json')
    found: Leg = json.loads(path.read_text()) if path.exists() else {'cap': 0}
    spec = ['-m', 'mazurtate.darmon', '--out']
    if found.get('cap', cap) < cap:
        child = [sys.executable, *spec, str(path), '--leg', json.dumps(job), '--cap', str(cap)]
        done = subprocess.run(child, check=False, cwd=LEARN)  # noqa: S603 — our own module, argv built here
        if done.returncode:
            path.write_text(json.dumps({'cap': cap, 'exit': done.returncode}))
        found = json.loads(path.read_text())
    if 'cap' in found:
        return found
    if not side.exists() or json.loads(side.read_text())['code'] != CODE:
        child = [sys.executable, *spec, str(side), '--pairing', json.dumps(job)]
        subprocess.run(child, check=True, cwd=LEARN)  # noqa: S603 — as above
    return found | {'pairing': json.loads(side.read_text())['pairing']}


def solve(rows_: Sequence[dict[str, Any]], target: Callable[[dict[str, Any]], int], p: int) -> list[fp.Vector]:
    """Every (a, b, c) with aP + bQ + cR equal to the target under every row's functional."""
    return fp.solutions([(r['P'], r['Q'], r['R'], target(r)) for r in rows_], p)


def klass(found: Leg, p: int, perm: Sequence[int] | None = None) -> Vec | None:
    """Z_ℓ = Σ k·σ^k y_L as (a, b) in E(Q)/p, or None unless the trace is 0, the solution unique and its R-part 0.

    `perm` relabels the p conjugates first, the scramble control.
    """
    order = perm or range(p)

    def lam(r: dict[str, Any]) -> list[int]:
        return [r['lam'][k] for k in order]

    traced = all(sum(lam(r)) % p == 0 for r in found['rows'])
    sols = solve(found['rows'], lambda r: sum(k * v for k, v in enumerate(lam(r))) % p, p)
    return (sols[0][0], sols[0][1]) if traced and len(sols) == 1 and sols[0][2] == 0 else None


def robust(side: dict[str, Any], p: int) -> bool:
    """The pairing estimate is accepted: ℓ inert, a strict majority per value, additive, π's p-part not trivial."""
    return bool(side['inert'] and side['majority'] and side['additive'] and side['e_pi'] % p)


def w_vector(side: dict[str, Any], p: int, sign: int = 1) -> Vec:
    """W = ⟨Q, NR⟩·P − ⟨P, NR⟩·Q in E(Q)/p, the values in log base π's p-part; `sign` −1 inverts π (the flip)."""
    scale = side['n'] // side['m'] * pow(sign * side['e_pi'], -1, p)
    return side['modes'][1] * scale % p, -side['modes'][0] * scale % p


def outer(u: Vec, v: Vec, p: int) -> Matrix:
    """The tensor u ⊗ v mod p."""
    return ((u[0] * v[0] % p, u[0] * v[1] % p), (u[1] * v[0] % p, u[1] * v[1] % p))


def plus(a: Matrix, b: Matrix, p: int) -> Matrix:
    """The sum a + b mod p."""
    return (((a[0][0] + b[0][0]) % p, (a[0][1] + b[0][1]) % p), ((a[1][0] + b[1][0]) % p, (a[1][1] + b[1][1]) % p))


def times(k: int, a: Matrix, p: int) -> Matrix:
    """k·a mod p."""
    return ((k * a[0][0] % p, k * a[0][1] % p), (k * a[1][0] % p, k * a[1][1] % p))


def measure(z: tuple[Vec, Vec], ws: tuple[Vec, Vec], ns: tuple[int, int], sha: int, p: int) -> dict[str, list[int]]:
    """Per coefficient of x₁², x₂², x₁x₂, every F in F_p^× with class side = F·Ш·(pairing side)."""
    z1, z2 = z
    w1, w2 = ws
    n1, n2 = ns[0] % p, ns[1] % p
    heegner_ = {
        'x1^2': outer(z1, z1, p),
        'x1x2': plus(outer(z1, z2, p), outer(z2, z1, p), p),
        'x2^2': outer(z2, z2, p),
    }
    predicted = {
        'x1^2': times(sha * n2 * pow(n1, -1, p), outer(w1, w1, p), p),
        'x1x2': times(sha, plus(outer(w1, w2, p), outer(w2, w1, p), p), p),
        'x2^2': times(sha * n1 * pow(n2, -1, p), outer(w2, w2, p), p),
    }
    return {c: [f for f in range(1, p) if heegner_[c] == times(f, predicted[c], p)] for c in COEFFICIENTS}


def single(f: list[int]) -> int | None:
    """The one F a coefficient fixes, else None."""
    return f[0] if len(f) == 1 else None


def scale(iA: int, c_tw: int, m: int, p: int) -> dict[str, int]:  # noqa: N803 — the index's name in the record
    """The four values of F the `scale` cases registered against one another, and the prediction Hm2, mod p.

    Each is the registered value times `SQUARED`, so Hm2 is m²/iA² and H2 is 1/iA².
    """
    values = {
        'H0': Fraction(1, iA**2),
        'H1': Fraction(4, iA**2),
        'H2': Fraction(1, 4 * iA**2),
        'H6': Fraction(c_tw, 2) ** 2,
        'Hm2': Fraction(m**2, 4 * iA**2),
    }
    return {h: v.numerator * SQUARED * pow(v.denominator, -1, p) % p for h, v in values.items()}


def hypotheses(w: World, p: int) -> dict[str, bool]:
    """Castella–Sano's Thm 2.6 (arXiv:2611.34704) at (E, K, p), those checked here.

    (a) is good ordinary reduction, p ∤ N with p ∤ a_p. (b) p ∤ h_K holds with h_K = 1, and (f) E(F_ℓ²)[p] = 0 with
    p ∤ a_ℓ; (c), ρ_{E,p} surjective on G_K, is not checked. (g), E[p] ramified at every ℓ | N, holds when
    p ∤ v_ℓ(Δ), the Tate curve's criterion.
    """
    a_p = int(pari.ellap(w.e, p))
    bad = pari.factor(w.conductor)[0]
    return {
        'a_ordinary': w.conductor % p != 0 and a_p % p != 0,
        'd_split': int(pari.kronecker(w.d, p)) == 1,
        'e_not_anomalous': (p + 1 - a_p) % p != 0,
        'g_ramified': all(int(pari.valuation(w.e.disc(), q)) % p != 0 for q in bad),
    }


def evaluate(case: dict[str, Any], legs: tuple[Leg, Leg]) -> dict[str, Any]:
    """One two-prime case: its validity, both sides, the measured F, the verdicts and the flip and swap controls."""
    w = world(case['curve'], case['d'])
    p, l1, l2 = case['p'], case['l1'], case['l2']
    a = (int(pari.ellap(w.e, l1)), int(pari.ellap(w.e, l2)))
    out: dict[str, Any] = {k: case[k] for k in ('curve', 'd', 'id', 'l1', 'l2', 'p')}
    out |= {'a': list(a), 'c_tw': w.c_tw, 'castella_sano': hypotheses(w, p), 'iA': w.index, 'm': w.tamagawa}
    out['sha'] = w.sha
    if any('cap' in g for g in legs):
        return out | {'verdict': 'cap', 'cap': [g.get('cap') for g in legs]}
    out['digits'] = [g['digits'] for g in legs]
    out['seconds'] = [g['seconds'] for g in legs]
    single_ = (klass(legs[0], p), klass(legs[1], p))
    problems = [f'class at l{i + 1}' for i, z in enumerate(single_) if z is None]
    problems += [f'pairing at l{i + 1}' for i, g in enumerate(legs) if not robust(g['pairing'], p)]
    problems += ['p | Ш'] * (w.sha % p == 0)
    if problems:
        return out | {'problems': problems, 'verdict': 'invalid'}
    z1, z2 = single_[0] or (0, 0), single_[1] or (0, 0)
    zp = ((a[1] * z1[0] % p, a[1] * z1[1] % p), (a[0] * z2[0] % p, a[0] * z2[1] % p))
    ws = (w_vector(legs[0]['pairing'], p), w_vector(legs[1]['pairing'], p))
    ns = (legs[0]['pairing']['n'], legs[1]['pairing']['n'])
    found = measure(zp, ws, ns, w.sha, p)
    rival = scale(w.index, w.c_tw, w.tamagawa, p)
    open_ = any(len(f) == p - 1 for f in found.values())  # both sides 0 there: any F fits

    def passes(m: dict[str, list[int]], value: int) -> bool:
        return all(single(f) == value for f in m.values())

    flip = measure(zp, (ws[0], w_vector(legs[1]['pairing'], p, -1)), ns, w.sha, p)
    swap = measure((zp[1], zp[0]), ws, ns, w.sha, p)
    want = rival['Hm2']
    return out | {
        'agree': passes(found, want),
        'det_w': (ws[0][0] * ws[1][1] - ws[0][1] * ws[1][0]) % p,
        'eps': [e for e in (1, -1) if passes(found, SQUARED * e % p)],
        'f': found,
        'flip': passes(flip, want),
        'predicted': want,
        'survives': [h for h, v in rival.items() if passes(found, v)],
        'swap': passes(swap, want),
        'verdict': 'agree' if passes(found, want) else 'degenerate' if open_ else 'disagree',
        'w': [list(v) for v in ws],
        'z': [list(z1), list(z2)],
        'zp': [list(v) for v in zp],
    }


def scramble(case: dict[str, Any], legs: tuple[Leg, Leg]) -> dict[str, int]:
    """Every permutation of the p conjugates, on both primes' class sides: how many pass the registered ε-rule.

    The affine ones, k → a·k + b, only relabel σ (Z scales by 1/a), so they should pass up to a sign at p = 5; every
    other one should not.
    """
    w = world(case['curve'], case['d'])
    p = case['p']
    a = (int(pari.ellap(w.e, case['l1'])), int(pari.ellap(w.e, case['l2'])))
    ws = (w_vector(legs[0]['pairing'], p), w_vector(legs[1]['pairing'], p))
    ns = (legs[0]['pairing']['n'], legs[1]['pairing']['n'])
    affine = {tuple((s * k + t) % p for k in range(p)) for s in range(1, p) for t in range(p)}
    tally = {'affine_fail': 0, 'affine_pass': 0, 'other_fail': 0, 'other_pass': 0}
    for perm in itertools.permutations(range(p)):
        z1, z2 = klass(legs[0], p, perm), klass(legs[1], p, perm)
        ok = False
        if z1 is not None and z2 is not None:
            zp = ((a[1] * z1[0] % p, a[1] * z1[1] % p), (a[0] * z2[0] % p, a[0] * z2[1] % p))
            found = measure(zp, ws, ns, w.sha, p)
            ok = any(all(single(f) == SQUARED * e % p for f in found.values()) for e in (1, -1))
        tally[('affine_' if perm in affine else 'other_') + ('pass' if ok else 'fail')] += 1
    return tally


def outcome(found: Leg, p: int) -> dict[str, Any]:
    """One single-prime case: Z_ℓ against the line W spans."""
    if 'cap' in found:
        return {'outcome': 'cap'}
    z = klass(found, p)
    if z is None:
        return {'outcome': 'class undetermined'}
    if not robust(found['pairing'], p):
        return {'outcome': 'pairing not robust', 'z': list(z)}
    w = w_vector(found['pairing'], p)
    zl, wl = fp.normalise(z, p), fp.normalise(w, p)
    verdict = 'zero' if zl is None and wl is None else 'agree' if zl == wl else 'disagree'
    return {'line': None if wl is None else list(wl), 'outcome': verdict, 'w': list(w), 'z': list(z)}


def tail(chances: Sequence[float], k: int) -> float:
    """P(at least k successes) for independent trials with these chances."""
    dist = [1.0]
    for c in chances:
        dist = [a * (1 - c) + b * c for a, b in itertools.zip_longest([*dist, 0.0], [0.0, *dist], fillvalue=0.0)]
    return sum(dist[k:])


def census(cases: Sequence[dict[str, Any]], legs: Sequence[Leg]) -> dict[str, Any]:
    """The single-prime cases: outcomes, and the zeros by D against 1/p² each, the chance both values vanish."""
    rows_ = [c | outcome(g, c['p']) for c, g in zip(cases, legs, strict=True)]
    done = [r for r in rows_ if r['outcome'] != 'cap']
    zeros = [r for r in done if r['outcome'] == 'zero']
    by_d: dict[str, Any] = {}
    for d in sorted({r['d'] for r in done}):
        here = [1 / r['p'] ** 2 for r in done if r['d'] == d]
        k = sum(r['d'] == d for r in zeros)
        by_d[str(d)] = {'cases': len(here), 'expected': round(sum(here), 2), 'p_value': round(tail(here, k), 3)}
        by_d[str(d)]['zeros'] = k
    return {
        'cases': rows_,
        'counts': dict(sorted(Counter(r['outcome'] for r in rows_).items())),
        'zeros_by_d': by_d,
        'zeros_expected': round(sum(1 / r['p'] ** 2 for r in done), 2),
    }


def run(cache_dir: Path, workers: int, cap: int, only: set[str] | None = None) -> dict[str, Any]:
    """Every registered case, two-prime and single-prime, with the registration beside the verdicts.

    A two-prime case's legs take σ_i a p-th power at the other prime; `only` keeps the case ids and the single-prime
    cases "curve D l" it names.
    """
    reg = registered()
    every = [c | {'set': s} for s in SETS for c in reg[s]['cases'] if only is None or c['id'] in only]
    singles = [c for c in reg['census']['cases'] if only is None or f'{c["curve"]} {c["d"]} {c["ell"]}' in only]
    cases = [c for c in every if c['id'] not in NOT_RUN]
    jobs: list[Job] = [
        (c['curve'], c['d'], c['p'], on, artin(world(c['curve'], c['d']), on, c['p'], off))
        for c in cases
        for on, off in ((c['l1'], c['l2']), (c['l2'], c['l1']))
    ]
    jobs += [
        (c['curve'], c['d'], c['p'], c['ell'], artin(world(c['curve'], c['d']), c['ell'], c['p'])) for c in singles
    ]
    caps = [cap] * (2 * len(cases)) + [reg['census']['cap']['seconds']] * len(singles)
    with ThreadPoolExecutor(workers) as pool:
        legs = list(pool.map(spawn, jobs, [cache_dir] * len(jobs), caps))
    pairs = {c['id']: (legs[2 * i], legs[2 * i + 1]) for i, c in enumerate(cases)}
    out = {
        'cases': [
            evaluate(c, pairs[c['id']]) | {k: c[k] for k in ('overrun', 'set') if k in c}
            if c['id'] in pairs
            else {k: c[k] for k in ('curve', 'd', 'id', 'l1', 'l2', 'p', 'set')}
            | {'verdict': 'not run', 'why': NOT_RUN[c['id']]}
            for c in every
        ],
        'census': census(singles, legs[2 * len(cases) :]),
        'registered': reg,
    }
    if 'c8' in pairs and all('cap' not in g for g in pairs['c8']):
        out['scramble'] = scramble(next(c for c in cases if c['id'] == 'c8'), pairs['c8'])
    return out


def main(argv: Sequence[str] | None = None) -> None:
    """Every case; or, as `spawn`'s children, one leg's class side (--leg) or pairing side (--pairing) into --out."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path.home() / '.cache/maths/darmon')
    parser.add_argument('--cap', type=int, default=CAP)
    parser.add_argument('--leg')
    parser.add_argument('--only', help='case ids, or "curve D l" for single-prime cases, comma-separated')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--pairing')
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args(argv)
    if args.leg or args.pairing:
        label, d, p, ell, prime = json.loads(args.leg or args.pairing)
        job: Job = (label, d, p, ell, tuple(prime))
        found = leg(job, args.cap) if args.leg else {'code': CODE, 'pairing': pairing(world(label, d), ell, p, job[4])}
        part = args.out.with_suffix('.part')
        part.write_text(json.dumps(found))
        part.replace(args.out)
        return
    args.cache.mkdir(parents=True, exist_ok=True)
    only = None if args.only is None else set(args.only.split(','))
    start = time.monotonic()
    out = run(args.cache, args.workers, args.cap, only) | {'cap': args.cap}
    out['seconds'] = round(time.monotonic() - start)
    (args.out / 'darmon.json').write_text(json.dumps(out, indent=2, sort_keys=True, ensure_ascii=False) + '\n')


if __name__ == '__main__':  # pragma: no cover
    main()
