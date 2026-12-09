import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from mazurtate import leading, pairs
from mazurtate.leading import pari


def test_each_basis_is_saturated_sha_is_1_and_the_constants_are_sha_over_c_t_squared() -> None:
    for label in pairs.CURVES:
        c = pairs.curve(label).base
        basis = list(c.basis)
        regulator = pari.matdet(pari.ellheightmatrix(c.e, basis))
        saturated = pari.matdet(pari.ellheightmatrix(c.e, pari.ellsaturation(c.e, basis, 100)))
        assert abs(float(saturated / regulator) - 1) < 1e-12, label
        sha = pari.lfun(c.e, 1, 2) / 2 / (pari.ellbsd(c.e) * regulator)
        assert abs(float(sha) - 1) < 1e-12, label
    assert {
        k: (pairs.curve(k).tamagawa, pairs.curve(k).torsion, str(pairs.curve(k).constant)) for k in pairs.CURVES
    } == {
        '389a1': (1, 1, '1'),
        '433a1': (1, 1, '1'),
        '446d1': (2, 1, '1/2'),
        '571b1': (1, 1, '1'),
        '1088j1': (4, 2, '1/16'),
    }


def test_the_manin_table_gives_pari_s_symbols() -> None:
    rank0 = pairs.build((0, -1, 1, -10, -20), ())
    assert rank0.den == 5
    for c in (pairs.curve(k) for k in pairs.CURVES):
        s = 41 * 61
        a = np.array([x for x in range(1, s, 37) if math.gcd(x, s) == 1], dtype=np.int64)
        found = pairs.symbols(c, s, a)
        for x, v in zip(a, found, strict=True):
            want = Fraction(
                str(
                    c.base.scale * pari.mseval(c.base.symbol[0], c.base.symbol[1], pari([pari('oo'), pari(int(x)) / s]))
                )
            )
            assert want == v, (x, s)
    with pytest.raises(ValueError, match=r'\[1/7\]⁺ is not integral'):
        pairs.symbols(rank0, 7, np.array([1, 2], dtype=np.int64))


def test_the_prime_level_class_is_leading_s() -> None:
    c = pairs.curve('389a1')
    assert pairs.theta(c, (17,), (3,)) == ([5], {})
    for ell in (23, 41, 113):
        g = pairs.generator(ell, 7)
        found = pairs.theta(c, (ell,), (g,))
        assert found is not None
        assert found[0][0] == leading.graded(leading.theta(c.base, ell, g), (ell - 1) // 2, 2)


def test_theta_outside_i2(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setitem(pairs.CURVES, '37a1', ((0, 0, 1, -1, 0), ((0, 0),)))
    found = [pairs.theta(pairs.curve('37a1'), (ell,), (pairs.generator(ell, 1),)) for ell in (7, 11, 13, 17, 19)]
    assert None in found  # rank 1: degree 1 not divisible by n
    monkeypatch.setattr(pairs, 'symbols', lambda _c, _s, a: np.ones_like(a))
    assert pairs.mixed('389a1', 31, 41, 3, 6) is None  # augmentation ≠ 0


def test_the_generator_is_a_generator_and_its_logs_invert_it() -> None:
    for ell in (7, 41, 1931):
        g = pairs.generator(ell, 3)
        assert int(pari.znorder(pari.Mod(g, ell))) == ell - 1
        table = pairs.logs(ell, g)
        assert all(pow(g, int(table[x]), ell) in (x, ell - x) for x in range(1, ell))
    assert pairs.generator(41, 1) != pairs.generator(41, 2)


def test_the_pairing_refuses_a_value_that_moves_with_the_auxiliary_point(monkeypatch: pytest.MonkeyPatch) -> None:
    refused = 0
    for ell in pairs.primes('446d1', 60):
        g = pairs.generator(ell, 1)
        pairs.form('446d1', ell, g)  # with c = 2, one value
        try:
            pairs.form('446d1', ell, g, tamagawa=1)
        except ValueError:
            refused += 1
    assert refused > 5
    monkeypatch.setattr(leading, 'AUX', ((1, 1, 1),))
    c = pairs.curve('389a1').base
    with pytest.raises(ValueError, match='at 17 gives'):
        pairs.pair(c, c.basis[0], leading.combine(c, (12, 0)), 17, 3)


def test_phi_is_the_pairing_against_c_n_y_read_straight() -> None:
    for label in pairs.CURVES:
        c = pairs.curve(label)
        for ell in pairs.primes(label, 23):
            g = pairs.generator(ell, 1)
            f = pairs.form(label, ell, g)
            ny = [pari.ellmul(c.base.e, p, c.tamagawa * f['N']) for p in c.base.basis]
            n = (ell - 1) // 2
            assert f['phi'] == [[pairs.pair(c.base, p, q, ell, g) % n for q in ny] for p in c.base.basis], (label, ell)


def meet(a: pairs.Matrix, b: pairs.Matrix, height: object) -> pairs.Matrix:
    """A basis (columns) of the intersection of two lattices of Z², given by column bases, LLL-reduced in the height."""
    x, y = (pari.matrix(2, 2, [m[0][0], m[0][1], m[1][0], m[1][1]]) for m in (a, b))
    k = pari.matkerint(pari.concat(x, -y))
    h = pari.mathnf(
        x * pari.matrix(2, int(pari.matsize(k)[1]), [k[i, j] for i in range(2) for j in range(int(pari.matsize(k)[1]))])
    )
    h = h * pari.qflllgram(pari.mattranspose(h) * height * h)
    return [[int(h[i, j]) for j in range(2)] for i in range(2)]


def test_j_s_times_the_polar_of_the_s_level_pairings_is_the_polar_of_the_forms() -> None:
    for label, (l1, l2) in itertools.product(pairs.CURVES, ((7, 13), (13, 19), (13, 37))):
        c = pairs.curve(label)
        g1, g2 = pairs.generator(l1, 1), pairs.generator(l2, 1)
        f1, f2 = pairs.form(label, l1, g1), pairs.form(label, l2, g2)
        cs = meet(f1['C'], f2['C'], pari.ellheightmatrix(c.base.e, list(c.base.basis)))
        js = f1['N'] * f2['N'] // abs(cs[0][0] * cs[1][1] - cs[0][1] * cs[1][0])
        qs = [leading.combine(c.base, (c.tamagawa * cs[0][k], c.tamagawa * cs[1][k])) for k in range(2)]
        a, b = (
            [[pairs.pair(c.base, p, q, ell, g) for q in qs] for p in c.base.basis] for ell, g in ((l1, g1), (l2, g2))
        )
        g = math.gcd((l1 - 1) // 2, (l2 - 1) // 2)
        assert (js * pairs.polar(a, b) - pairs.polar(f1['phi'], f2['phi'])) % g == 0, (label, l1, l2)


def test_the_identity_on_each_curve_with_the_constants_fixed_in_advance() -> None:
    found = pairs.run(70, pairs.SEED, 2)
    for label in pairs.CURVES:
        at = found[label]
        assert at['pairs']['mismatch'] == [], label
        assert at['pairs']['1']['match'] == at['pairs']['1']['nontrivial'] > 10, label
        assert at['prime']['match'] == at['prime']['levels'], label
        assert at['symmetric'] == at['prime']['levels'], label
    assert found['control']['1']['match'] < found['control']['1']['nontrivial'] / 2


def test_the_identity_does_not_depend_on_the_generators() -> None:
    for seed in (1, 2):
        at = pairs.run(50, seed, 1)
        assert all(at[label]['pairs']['mismatch'] == [] for label in pairs.CURVES)
        assert all(at[label]['prime']['match'] == at[label]['prime']['levels'] for label in pairs.CURVES)


def test_levels_outside_i2_or_failing_are_counted() -> None:
    rows = {17: {'N': 18, 'phi': [[0, 0], [0, 0]], 'theta': None}, 41: {'N': 45, 'phi': [[1, 0], [0, 1]], 'theta': 0}}
    assert pairs.prime('389a1', rows) == {'levels': 2, 'match': 0, 'outside': 1}
    found = pairs.identity('389a1', {}, {(41, 61): None})
    assert (found['inI2'], found['pairs'], found['mismatch']) == (0, 1, [])
    at = pairs.level('389a1', 17, pairs.SEED)
    assert at['theta'] is not None
    assert (at['N'], at['j']) == (24, 1)


def test_three_primes_are_the_two_prime_class_times_a_minus_2() -> None:
    c = pairs.curve('389a1')
    for ells in ((7, 13, 19), (11, 31, 41), (13, 37, 61)):
        gens = [pairs.generator(ell, 1) for ell in ells]
        found = pairs.theta(c, ells, gens)
        assert found is not None
        for (i, k), m in zip(itertools.combinations(range(3), 2), ('01', '02', '12'), strict=True):
            (o,) = set(range(3)) - {i, k}
            a = ells[o] + 1 - int(pari.ellcard(pari.ellinit(list(c.base.ainvs), ells[o])))
            two = pairs.mixed('389a1', ells[i], ells[k], gens[i], gens[k])
            assert two is not None
            g = math.gcd((ells[i] - 1) // 2, (ells[k] - 1) // 2)
            assert (found[1][m] - (a - 2) * two) % g == 0, (ells, m)


def test_the_lemma_on_every_curve_at_3_5_7() -> None:
    for label in pairs.CURVES:
        found = pairs.lemma(label, 400, (3, 5, 7), pairs.SEED)
        assert all(t['other'] == 0 for t in found.values()), label
        assert all(t['line'] + t['zero'] == t['levels'] for t in found.values()), label
        assert found['3']['line'] > 5, label


def test_forms_lines_and_radicals() -> None:
    assert pairs.radical([[0, 0], [0, 5]], 5) == 'all'
    assert pairs.radical([[1, 0], [0, 1]], 5) == 'none'
    assert pairs.radical([[0, 0], [0, 1]], 5) == '1:0'
    assert pairs.radical([[1, 2], [2, 4]], 5) == '1:2'
    assert pairs.line((0, 3), 5) == '0:1'
    assert pairs.wedge('1:2', '0:1', 5) == 1
    assert (pairs.modulus(Fraction(1, 16), 40), pairs.modulus(Fraction(1), 40), pairs.odd(40)) == (5, 40, 5)
    assert pairs.scaled(Fraction(1, 2), 3, 5) == 4


def test_the_shadow_s_cases() -> None:
    c = pairs.curve('389a1')
    found = {
        ell: pairs.shadow(c, ell, 3)
        for ell in pairs.primes('389a1', 400)
        if pari.ellcard(pari.ellinit(list(c.base.ainvs), ell)) % 3 == 0
    }
    assert {'noncyclic', 'all'} <= set(found.values())
    assert pairs.shadow(c, 41, 5) == '1:3'


def test_the_lines_from_mixed_coefficients_alone() -> None:
    found = pairs.lines('389a1', 5, 700, pairs.SEED, 2)
    assert [v['l'] for v in found['levels']] == [41, 61, 131, 211, 251, 271, 571, 641]
    assert [v['line'] for v in found['levels']] == ['1:3', '1:0', '1:4', '1:4', '0:1', '1:2', '1:1', '1:0']
    assert all(v['line'] == v['radical'] for v in found['levels'])
    assert found['same'] == [28, 28]
    assert found['crossratio'][0] == found['crossratio'][1] > 0
    assert found['matrix'][2][3] == 0  # 131 and 211 share 1:4
    small = pairs.lines('389a1', 3, 400, pairs.SEED, 1)
    assert small['same'][0] == small['same'][1]


def test_main_writes_the_report(tmp_path: Path) -> None:
    pairs.main(['--out', str(tmp_path), '--bound', '40', '--lemma', '100', '--lines', '5:300', '--workers', '2'])
    report = json.loads((tmp_path / 'pairs.json').read_text())
    assert set(report['curves']) == {*pairs.CURVES, 'control'}
    assert {k: report['lines']['5']['levels'][0][k] for k in ('a', 'l', 'line')} == {'a': -3, 'l': 41, 'line': '1:3'}
    assert report['seed'] == pairs.SEED
