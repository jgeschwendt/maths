from fractions import Fraction

import numpy as np

from kolyvagin import heegner, sieve
from kolyvagin.heegner import pari

A = (0, 1, 1, -2, 0)  # 389a1; P = (0, 0) and Q = (1, 0) generate E(Q)
E = pari.ellinit(list(A))
P, Q = (Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))
FIELD = heegner.field(E, 389, -7, 5, 40)
SHADOW = heegner.shadow(FIELD, 3, 30)  # τ_{5,3} = δ(Q): Jetchev–Lauter–Stein's class, on the kernel line 0:1
FIBRES = [sieve.fibre(E, q, 3, w) for q, w in zip(SHADOW.primes, SHADOW.images, strict=True)]


def test_the_group_law_mod_q_agrees_with_pari() -> None:
    q = 709
    u, v = (0, 0), (1, 0)
    for s, t in ((u, v), (u, u), (None, u), (u, None)):
        mine = sieve.add(A, q, s, t)
        theirs = pari.elladd(pari.ellinit(E, q), [0] if s is None else list(s), [0] if t is None else list(t))
        assert mine == (int(pari.lift(theirs[0])), int(pari.lift(theirs[1])))
    assert sieve.add(A, q, (0, 0), (0, q - 1)) is None  # (0, 0) + (0, −1) = O


def test_the_shadow_alone_finds_q_on_its_coset_and_p_on_no_line() -> None:
    assert SHADOW.traces_vanish
    assert sieve.scalar(FIBRES, Q) == 1
    assert sieve.scalar(FIBRES, (Fraction(1), Fraction(-1))) == 2  # −Q
    assert sieve.scalar(FIBRES, P) is None
    three_q = pari.ellmul(E, [1, 0], 3)
    assert sieve.scalar(FIBRES, (Fraction(str(three_q[0])), Fraction(str(three_q[1])))) == 0


def test_each_fibre_counts_e_fq_and_reduces_points_at_infinity() -> None:
    f = FIBRES[0]
    # two points over x unless y = −y − a3 (here a1 = 0, a3 = 1), plus the point at infinity
    points = 1 + sum((1 if (2 * int(f.y[x]) + 1) % f.q == 0 else 2) for x in range(f.q) if f.on[x])
    assert points == int(pari.ellcard(pari.ellinit(E, f.q)))
    assert f.signed((Fraction(1, f.q * f.q), Fraction(1, f.q**3))) == 0
    assert np.array_equal(f.allowed('standard'), sieve.abscissas(A, f.q))
    assert (f.allowed('coset') <= f.allowed('line')).all()
    assert (f.allowed('line') <= f.allowed('standard')).all()


def test_a_zero_target_allows_only_divisible_points() -> None:
    f = sieve.fibre(E, FIBRES[0].q, 3, None)
    assert f.target == 0
    assert np.array_equal(f.allowed('line'), f.on & (f.value == 0))


def test_the_grid_counts_coprime_pairs() -> None:
    assert sieve.mobius_count(10, 1) == 10
    assert sieve.mobius_count(10, 6) == 3
    brute = sum(1 for s in range(1, 4) for a in range(-10, 11) if s * s <= 10 and np.gcd(a, s) == 1)
    assert sieve.grid(10) == brute


def test_residues_crt_and_the_curve_test() -> None:
    mask = np.array([True, False, True, False, False, True])  # q = 5: x ∈ {0, 2}, and the point at infinity
    assert sieve.residues(mask, 5, 5).tolist() == [1, 2, 3, 4]
    assert sieve.residues(np.array([True, False, False, False, False, False]), 5, 10).tolist() == []
    assert sieve.residues(mask, 5, 2).tolist() == [0, 3]  # a ≡ x·4 mod 5
    both = sieve.crt(np.array([1]), 3, np.array([2, 4]), 5)
    assert sorted(both.tolist()) == [4, 7]
    assert sieve.on_curve(A, Fraction(0)) == P
    assert sieve.on_curve(A, Fraction(-3)) is None  # the discriminant is negative
    assert sieve.on_curve(A, Fraction(2)) is None  # positive but not a square


def test_the_search_finds_what_ellratpoints_finds_and_the_shadow_keeps_a_coset() -> None:
    blind = {pt[0] for pt in sieve.search(A, [], 10).points}
    assert blind == {Fraction(str(pt[0])) for pt in pari.ellratpoints(E, 10)}
    standard = sieve.search(A, [(f.q, f.allowed('standard')) for f in FIBRES], 1000, cap=10**4)
    coset = sieve.search(A, [(f.q, f.allowed('coset')) for f in FIBRES], 1000, cap=10**4)
    assert len(standard.points) == 27
    assert coset.generated < standard.generated
    assert all(sieve.scalar(FIBRES, pt) in {1, 2} for pt in coset.points)
    assert Q[0] in {pt[0] for pt in coset.points}


def test_the_ladder_runs_one_two_five() -> None:
    assert list(sieve.ladder(20, 1000)) == [20, 50, 100, 200, 500, 1000]
