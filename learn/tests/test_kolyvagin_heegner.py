from fractions import Fraction
from itertools import combinations

import pytest

from kolyvagin import fp, heegner
from kolyvagin.forms import heegner_forms
from kolyvagin.heegner import pari

E = pari.ellinit([0, 1, 1, -2, 0])  # 389a1, Cremona's generators P = (0, 0) and Q = (1, 0)
BASIS = [pari([0, 0]), pari([1, 0])]
TWIST, R, TWIST_RANK = heegner.twist_generator(E, -7)


def test_the_trace_of_y3_to_q_sqrt21_is_steins_point() -> None:
    # Stein 2011, §9: for K = Q(√−7), c = 3, z₃ = (−131/84, 1091/3528·√21 − 1/2)
    points = heegner.numeric_points(E, heegner_forms(389, -7, 3), -63, 60)
    conjugates = points + [pari.conj(p) for p in points]
    xs = set()
    for four in combinations(conjugates, 4):
        s = pari([0])
        for p in four:
            s = pari.elladd(E, s, p)
        if len(s) == 2 and abs(s[0] + pari(Fraction(131, 84))) < pari(10) ** -40 > abs(pari.imag(s[1])):
            xs.add(round(float(pari.real(s[1]) + pari('1/2')) ** 2 * 3528**2 / 1091**2))
    assert xs == {21}


def test_steins_class_tau_3_2_is_delta_of_00() -> None:
    # Stein 2011, §9: 0 ≠ τ_{3,2} = δ((0, 0)) ∈ Sel^(2)(E/Q)
    f = heegner.field(E, 389, -7, 3, 40)
    d = heegner.derived(f, BASIS, 2, 30)
    assert int(pari.poldegree(f.z)) == 8
    assert d.solutions == ((1, 0),)
    assert d.traces_vanish
    # p = 2 is outside the drafts' hypotheses; the kernel at 3 is the same line nonetheless
    assert fp.line(heegner.local_kernel(E, BASIS, 2, 3), 2) == (1, 0)


def test_the_mod_3_class_at_5_is_nonzero_and_on_the_predicted_line() -> None:
    # Jetchev–Lauter–Stein (arXiv:0707.0032): the mod-3 class at ℓ = 5 for K = Q(√−7) is not zero
    f = heegner.field(E, 389, -7, 5, 10)
    assert f.digits > 10  # 10 digits do not recognise g; the precision grew until it did
    d = heegner.derived(f, BASIS, 3, 30)
    assert d.solutions == ((0, 1),)
    assert fp.line(heegner.local_kernel(E, BASIS, 3, 5), 3) == (0, 1)
    assert not heegner.twist_divisible(TWIST, R, 3, 5)
    with pytest.raises(ValueError, match='order 7'):
        heegner.generator(f, next(heegner.split_primes(f, 5, 389))[1], 7)


def test_at_17_the_twist_point_dies_and_the_mod_3_class_is_zero() -> None:
    # Stein 2011, Table 8.3: τ_{17,3} = 0 for 389a1, D = −7
    f = heegner.field(E, 389, -7, 17, 60)
    assert heegner.derived(f, BASIS, 3, 20).solutions == ((0, 0),)
    assert heegner.twist_divisible(TWIST, R, 3, 17)
    assert TWIST_RANK == 1


def test_divisibility_without_p_torsion_holds_for_every_point() -> None:
    e5 = pari.ellinit(E, 5)  # #E(F_5) = 9, prime to 7
    assert heegner.functional(e5, 7) is None
    assert heegner.divisible(e5, 7)(pari('[Mod(0, 5), Mod(0, 5)]'))
