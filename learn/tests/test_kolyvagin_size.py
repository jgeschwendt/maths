import json
import math
from fractions import Fraction
from pathlib import Path

import pytest

from kolyvagin import rebuild, size
from kolyvagin.heegner import pari
from learn.cremona import parse

DATA = Path(__file__).parent / 'allgens.txt'
SHADOWS = Path(__file__).parent.parent / 'kolyvagin' / 'shadows.tsv'
E = pari.ellinit([0, 1, 1, -2, 0])
# the two least classes of 389a1 as `mise run rebuild` wrote them, and a row of another curve
ROWS = [
    r
    for r in SHADOWS.read_text().splitlines()
    if r.startswith(('curve', '389a1\t-7\t3\t2\t', '389a1\t-7\t5\t3\t', '571b1\t-7\t3\t2\t163\t'))
]


def test_cps_is_the_published_bound() -> None:
    # Sage's doctests for CPS_height_bound, and Cremona–Prickett–Siksek's Example 4
    published = [
        ([0, -1, 1, -10, -20], 2.8774743273580445),
        ([0, 0, 1, -1, 0], 0.16397076103046915),
        ([0, 0, 1, -7, 6], 0.0),
        ([1, -1, 1, 1376, -130], 0.6555158376972852),
        ([0, -459, 0, -3478, 169057], 0.4620981203),
    ]
    for ainvs, bound in published:
        assert abs(size.cps(pari.ellinit(ainvs)) - bound) < 1e-9


def test_alpha_is_table_1() -> None:
    assert size.alpha(9, 1) == 0
    assert size.alpha(6, 2) == Fraction(1, 2)  # I₂
    assert size.alpha(9, 5) == Fraction(6, 5)  # I₅
    assert size.alpha(-6, 2) == 1  # I₂*, c = 2
    assert size.alpha(-6, 4) == Fraction(3, 2)  # I₂*, c = 4
    assert [size.alpha(k, c) for k, c in ((3, 2), (4, 3), (-1, 4), (-4, 3), (-3, 2))] == [
        Fraction(1, 2),
        Fraction(2, 3),
        1,
        Fraction(4, 3),
        Fraction(3, 2),
    ]


def test_silverman_is_eclib_with_his_own_constant() -> None:
    # Sage prints 4.825400758180918 for 37a1 with Bremner's 0.961; Silverman's 0.973 adds 2 × 0.012
    assert abs(size.silverman(pari.ellinit([0, 0, 1, -1, 0])) - 4.825400758180918 - 0.024) < 1e-12
    assert size.silverman(E) > size.cps(E)


def test_the_bound_holds_on_every_point_listed() -> None:
    b = size.cps(pari.ellinit([1, 1, 1, -15, 16]))
    e = pari.ellinit([1, 1, 1, -15, 16])
    for pt in pari.ellratpoints(e, 10**4):
        assert math.log(rebuild.naive(Fraction(str(pt[0])))) <= float(pari.ellheight(e, pt)) + b + 1e-9


def test_the_regulator_bounds_the_search_and_the_search_returns_a_basis() -> None:
    r = size.regulator(E)
    assert abs(r - 0.15246017794314376) < 1e-12
    built = size.manin(E, size.cps(E), r)
    assert built.first.height == built.second.height == 2  # every point of naive height ≤ 2: four abscissas
    assert built.first.summary()['blind'] == 5
    assert [len(built.first.within), len(built.second.within)] == [1, 2]
    assert abs(size.det(E, built.basis) / r - 1) < 1e-9
    rep = size.report(E, built, [pari([0, 0]), pari([1, 0])])
    assert rep['same_lattice']
    assert rep['saturated']
    assert abs(rep['sha'] - 1) < 1e-9
    assert rep['gram'][0] * rep['product_bound'] == pytest.approx(4 * r / 3)
    with pytest.raises(ValueError, match='Hermite'):
        size.manin(E, 0, 1e-6)


def test_torsion_is_set_aside() -> None:
    line = next(row for row in DATA.read_text().splitlines() if parse(row).label == '1088j1')
    e = pari.ellinit(list(parse(line).ainvs))
    built = size.manin(e, size.cps(e), size.regulator(e))
    assert all(int(pari.ellorder(e, pt)) == 0 for pt in built.second.points)
    assert size.report(e, built, [rebuild.gp(g) for g in parse(line).gens[:2]])['same_lattice']
    assert size.reach(pari.ellinit([0, -1, 1, -10, -20]), 1, 3).points == ()  # 11a1: rank 0, every point torsion


def test_shadows_label_the_lattice_and_have_nothing_left_to_cut(tmp_path: Path) -> None:
    (tmp_path / 'shadows.tsv').write_text('\n'.join(ROWS) + '\n')
    results = size.shadows(tmp_path / 'shadows.tsv', '389a1')
    assert [(d, ell, list(res['p'])) for d, ell, res in results] == [(-7, 3, ['2']), (-7, 5, ['3'])]
    best = rebuild.chosen(rebuild.klasses(E, results))
    built = size.manin(E, size.cps(E), size.regulator(E))
    cut = size.pruned(E, best, built)
    assert cut['conditions'] == ['-7 3 2', '-7 5 3']
    assert (cut['candidates_on_lines'], cut['basis_on_lines']) == (2, True)
    rows = [r.split('\t') for r in size.lattice('389a1', E, built, best)]
    assert ['389a1', '1', '0', '0.327001', '1', '2'] in rows  # P₁ on the line of τ_{3,2}
    assert ['389a1', '0', '1', '0.476712', '1', '3'] in rows  # P₂ on that of τ_{5,3}
    assert ['389a1', '1', '1', '0.920758', '2', '-'] in rows
    assert all(float(r[3]) <= size.WINDOW * built.second.bound for r in rows)
    one = rebuild.chosen(rebuild.klasses(E, results[:1]))
    assert not size.pruned(E, one, built)['basis_on_lines']  # one line holds no basis


def test_main_writes_the_tables(tmp_path: Path) -> None:
    (tmp_path / 'shadows.tsv').write_text('\n'.join(ROWS) + '\n')
    size.main(['--data', str(DATA), '--out', str(tmp_path), '--curves', '389a1,433a1'])
    report = json.loads((tmp_path / 'size.json').read_text())
    assert report['389a1']['shadows']['candidates_on_lines'] == 2
    assert report['433a1']['shadows'] is None  # no shadow of 433a1 in this table
    assert report['433a1']['same_lattice']
    table = (tmp_path / 'size.tsv').read_text().splitlines()
    assert table[0] == size.HEADER
    assert {r.split('\t')[0] for r in table[1:]} == {'389a1', '433a1'}
