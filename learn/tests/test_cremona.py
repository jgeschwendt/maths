from fractions import Fraction
from pathlib import Path

import pytest

from learn.cremona import families, is_test, j_invariant, on_curve, order, parse

LINES = (Path(__file__).parent / 'allgens.txt').read_text().splitlines()
CURVES = [parse(line) for line in LINES]


def test_a_line_is_the_curve_its_generators_first_then_torsion() -> None:
    curve = parse('65 a 1 [1,0,0,-1,0] 1 [2] [1:0:1] [0:0:1]')
    assert curve.label == '65a1'
    assert curve.isogeny_class == '65a'
    assert curve.ainvs == (1, 0, 0, -1, 0)
    assert curve.gens == ((Fraction(1), Fraction(0)),)
    # (0, 0) is the 2-torsion point: 2y + a1·x + a3 = 0 there
    assert curve.tgens == ((Fraction(0), Fraction(0)),)
    assert curve.torsion == (2,)


def test_a_point_x_y_z_is_x_over_z_y_over_z() -> None:
    (point,) = parse('189 b 3 [0,0,1,-3834,-91375] 1 [] [-286:-3:8]').gens
    assert point == (Fraction(-143, 4), Fraction(-3, 8))


def test_every_fixture_point_is_on_its_curve() -> None:
    assert all(on_curve(c.ainvs, p) for c in CURVES for p in c.gens + c.tgens)
    assert not on_curve((0, 0, 1, -1, 0), (Fraction(1), Fraction(1)))


def test_a_malformed_line_or_a_wrong_point_count_raises() -> None:
    with pytest.raises(ValueError, match='not an allgens line'):
        parse('# a comment')
    with pytest.raises(ValueError, match='2 points for rank 1'):
        parse('37 a 1 [0,0,1,-1,0] 1 [] [0:0:1] [1:0:1]')


def test_j_of_37a1_is_its_published_value() -> None:
    # LMFDB 37.a1: j = 110592/37
    assert j_invariant((0, 0, 1, -1, 0)) == Fraction(110592, 37)


def test_families_join_isogenies_and_twists_and_nothing_crosses_the_split() -> None:
    family = families(CURVES)
    # 11a, 99d, 176b and 704a are twists of one another
    assert {family[c] for c in ('11a', '99d', '176b', '704a')} == {'11a'}
    assert family['37a'] == '37a'
    assert family['37b'] == '37b'
    by_j: dict[Fraction, set[str]] = {}
    for c in CURVES:
        by_j.setdefault(j_invariant(c.ainvs), set()).add(family[c.isogeny_class])
    assert all(len(f) == 1 for f in by_j.values())
    side = {f: is_test(f) for f in family.values()}
    assert all(is_test(family[c.isogeny_class]) == side[family[c.isogeny_class]] for c in CURVES)


def test_class_order_is_conductor_then_letters_shorter_first() -> None:
    assert sorted(['1ba', '1z', '389a', '1088j'], key=order) == ['1z', '1ba', '389a', '1088j']


def test_the_split_holds_out_about_one_family_in_five() -> None:
    held = sum(is_test(f'{n}a') for n in range(10_000))
    assert 1800 < held < 2200
