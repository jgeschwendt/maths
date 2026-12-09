import json
from fractions import Fraction
from pathlib import Path

from kolyvagin import rebuild, run
from kolyvagin.heegner import pari
from learn.cremona import parse

DATA = Path(__file__).parent / 'allgens.txt'
LINE = next(line for line in DATA.read_text().splitlines() if parse(line).label == '389a1')
E = pari.ellinit([0, 1, 1, -2, 0])
A = (0, 1, 1, -2, 0)
RESULTS = [(-7, 3, rebuild.compute(LINE, -7, 3, [2])), (-7, 5, rebuild.compute(LINE, -7, 5, [3]))]
KS = rebuild.klasses(E, RESULTS)


def test_the_shadows_name_one_coset_per_p_and_carry_no_point() -> None:
    assert set(RESULTS[0][2]['p']['2']) == {'images', 'primes', 'traces_vanish'}
    assert [(k.p, k.nonzero) for k in KS] == [(2, True), (3, True)]
    assert rebuild.chosen([*KS, KS[0]]) == KS  # one per p, the least ℓ kept
    zero = rebuild.Klass(d=-7, ell=3, fibres=(), p=2)
    assert not zero.nonzero
    assert rebuild.chosen([zero]) == []


def test_masks_merge_per_prime() -> None:
    merged = rebuild.masks([KS[1], KS[1]], 'coset')
    assert [q for q, _ in merged] == [f.q for f in KS[1].fibres]


def test_each_class_keeps_its_generator_and_the_regulator_closes_the_basis() -> None:
    found = rebuild.kept(A, KS, 'line', 100)
    assert found[:2] == [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))]  # P on τ_{3,2}, Q on τ_{5,3}
    built = rebuild.rebuild(E, found)
    assert built['index'] == 1
    assert abs(built['saturated_ratio'] - 1) < 1e-9
    # two points on one line at p = 2 and at p = 3: index divisible by 6, and saturation recovers E(Q)
    joint = rebuild.rebuild(E, [(Fraction(-51, 25), Fraction(-57, 125)), (Fraction(-36, 169), Fraction(755, 2197))])
    assert joint['index'] % 6 == 0
    assert abs(joint['saturated_ratio'] - 1) < 1e-9
    verdict = rebuild.judge(E, parse(LINE).gens, KS, built)
    assert abs(verdict['cremona_over_basis'] - 1) < 1e-9
    assert verdict['scalars']['P'] == {'-7 3 2': 1, '-7 5 3': None}


def test_the_ladder() -> None:
    rows = [r.split('\t') for r in rebuild.ladder('389a1', E, KS, [10, 100])]
    assert rows[0][:3] == ['389a1', '10', '45']
    assert rows[1][-2:] == ['1', '19']  # one abscissa in both cosets at once below 100; 19 points in all


def test_naive_heights_and_points_for_pari() -> None:
    assert rebuild.naive(Fraction(-51, 25)) == 51
    assert rebuild.naive(Fraction(1, 9)) == 9
    assert str(rebuild.gp((Fraction(1, 4), Fraction(-3, 8)))) == '[1/4, -3/8]'


def test_main_writes_the_tables(tmp_path: Path) -> None:
    cache = tmp_path / 'cache'
    cache.mkdir()
    for d, ell, result in RESULTS:
        (cache / f'389a1_{-d}_{ell}.json').write_text(json.dumps(result))
    out = tmp_path / 'out'
    out.mkdir()
    common = ['--data', str(DATA), '--out', str(out), '--cache', str(cache), '--discriminants', '1', '--workers', '1']
    rebuild.main([*common, '--curves', '389a1:6,389a1:2', '--ladder', '100'])  # no Kolyvagin prime below 2: skipped
    report = json.loads((out / 'rebuild.json').read_text())
    assert report['389a1']['index'] == 1
    assert report['389a1']['conditions'] == ['-7 3 2', '-7 5 3']
    assert (out / 'generators.tsv').read_text() == 'curve\tnaive\n389a1\t1\n'  # (−1, 1) and (0, 0), both at 1
    assert len((out / 'shadows.tsv').read_text().splitlines()) == 1 + 30 + 30  # ℓ = 3 shared, listed once
    assert run.cases({'389a1': LINE}, '389a1:4', 1, cache)[0][3] == 3
