import json
from fractions import Fraction
from pathlib import Path

import pytest

from mazurtate import leading
from mazurtate.leading import pari


def test_each_basis_is_saturated_and_the_symbol_doubled_where_e_r_is_connected() -> None:
    for label, (_, basis) in leading.CURVES.items():
        c = leading.curve(label)
        if basis:
            saturated = pari.ellsaturation(c.e, list(c.basis), 100)
            ratio = pari.matdet(pari.ellheightmatrix(c.e, saturated)) / pari.matdet(pari.ellheightmatrix(c.e, c.basis))
            assert abs(float(ratio) - 1) < 1e-12
    assert {k: leading.curve(k).scale for k in leading.CURVES} == {
        '11a1': 2,
        '37a1': 1,
        '37b1': 1,
        '389a1': 1,
        '433a1': 2,
        '5077a1': 1,
    }


def test_the_symbols_are_l_over_omega_at_rank_0_and_birchs_twists_at_every_rank() -> None:
    found = {k: leading.normalisation(k) for k in leading.CURVES}
    assert [found[k]['l1'][0] for k in ('11a1', '37b1')] == ['2/5', '2/3']
    for k, f in found.items():
        assert abs(float(Fraction(f['l1'][0])) - f['l1'][1]) < 1e-30, k
        assert all(abs(float(s) - v) < 1e-12 for s, v in f['twists'].values()), k
    assert found['389a1']['twists']['5'][0] == '8'
    assert found['433a1']['twists']['13'][0] == '8'  # 4 before the doubling


def test_theta_refuses_a_symbol_that_is_not_integral() -> None:
    with pytest.raises(ValueError, match=r'\[1/7\]⁺ = 7/5'):
        leading.theta(leading.curve('11a1'), 7, 3)


def test_the_graded_class_and_where_it_is_not_in_i_r() -> None:
    # Alencar's worked example, 389a1 at 23: Σ a·[a/23]⁺ over all a, his sign, class 6 in I²/I³ ≅ Z/11
    assert leading.graded([0, -2, -2, 2, 0, 0, 2, -2, -2, 0, 4], 11, 2) == 6
    assert leading.graded([1, 0], 2, 1) is None  # augmentation 1
    assert leading.graded([0, 1, -1], 3, 2) is None  # degree 1 not divisible by 3
    assert leading.graded([0, 0, 0, -1, 1, 0, 1, -1], 8, 2) == 5


def test_389a1_at_17_both_sides_5_mod_8() -> None:
    found = leading.level(leading.curve('389a1'), 17)
    assert (found['analytic'], found['class'], found['j'], found['g']) == (5, 5, 1, 3)
    assert found['kernel'] == [[12, 0], [10, 2]]  # 12P and 10P + 2Q vanish mod 17
    assert found['logs'] == [[5, 1], [5, 0]]
    # the same element, Alencar's convention: twice ours with the other sign, 6 ≡ −2·8 at 23
    assert leading.level(leading.curve('389a1'), 23)['analytic'] == 8


def test_the_cross_ratio_is_undefined_where_a_term_is_o_or_vanishes() -> None:
    c = leading.curve('389a1')
    p, q = c.basis
    assert leading.cross(c, p, q, pari([0]), 17) is None
    assert leading.cross(c, p, q, pari.ellneg(c.e, p), 17) is None
    vanishing = leading.combine(c, (12, 0))
    assert leading.cross(c, p, vanishing, vanishing, 17) is None
    assert leading.cross(c, p, vanishing, q, 17) is not None


def test_no_auxiliary_point_left(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(leading, 'AUX', ((0, 0),))
    c = leading.curve('389a1')
    with pytest.raises(ValueError, match='no auxiliary point at 17'):
        leading.pairing(c, c.basis[0], leading.combine(c, (12, 0)), 17, 3)


def test_both_sides_agree_at_every_small_level() -> None:
    for label in leading.BOUNDS:
        found = leading.run(label, 60)
        assert found['match'] == found['levels'], label
    assert [row[0] for row in leading.run('37a1', 41)['rows']] == [5, 7, 11, 13, 17, 19, 23, 29, 31, 41]


def test_the_pairing_holds_its_checks() -> None:
    for label in ('37a1', '389a1', '5077a1'):
        found = leading.validate(label, 41)
        assert all(fails == 0 for _, fails in found.values()), label
    assert leading.validate('37a1', 41)['symmetric'] == [0, 0]
    assert leading.validate('389a1', 41)['basis'] == [22, 0]


def test_main_writes_the_report(tmp_path: Path) -> None:
    leading.main(['--out', str(tmp_path), '--bound', '30', '--check', '20'])
    report = json.loads((tmp_path / 'leading.json').read_text())
    assert {k: (v['levels'], v['match']) for k, v in report['curves'].items()} == {
        '37a1': (8, 8),
        '389a1': (8, 8),
        '433a1': (8, 8),
        '5077a1': (8, 8),
    }
    assert (report['example']['l'], report['example']['class']) == (17, 5)
    assert report['example']['points'][0].startswith('[189342513653835405031/')
    assert set(report['normalisation']) == set(leading.CURVES)
