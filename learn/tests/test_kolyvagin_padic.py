import json
from pathlib import Path

from kolyvagin import padic
from kolyvagin.heegner import pari

DATA = Path(__file__).parent / 'allgens.txt'
E = pari.ellinit([0, 1, 1, -2, 0])
OUT = padic.curve(E, 2, 4)


def test_the_first_good_ordinary_primes() -> None:
    assert padic.ordinary(E, 3) == [5, 7, 11]
    assert padic.ordinary(pari.ellinit([0, -1, 1, -10, -20]), 3) == [5, 7, 13]  # 11a1: 11 is bad


def test_the_l_side_gives_the_regulator_of_the_generators() -> None:
    order, leading = padic.predicted(E, 5, 4)
    assert order == 2
    # Cremona's generators judge: R₅ on them is the leading term, so |Sha| = 1 at 5 as well
    regulator = pari.ellpadicregulator(E, 5, 6, [pari([0, 0]), pari([1, 0])])
    assert padic.agreement(leading / regulator, 1, 5) >= 2
    assert OUT['primes']['5'] == {'leading': str(leading), 'order': 2}


def test_a_determinant_reads_the_index_and_nothing_else() -> None:
    assert [row['index_squared'] for row in OUT['pairs']] == [1, 1, 1, 1, 4, 4, 4, 9, 16, 25]
    assert all(row['p'][p]['agrees'] >= padic.MATCH for row in OUT['pairs'] for p in ('5', '7'))
    assert OUT['separated'] == 0
    # four bases: four different height matrices at 5, one determinant
    assert len({tuple(row['p']['5']['matrix']) for row in OUT['pairs'][:4]}) == 4
    broken = [{**row, 'p': {'5': {**row['p']['5'], 'agrees': 0}}} for row in OUT['pairs'][:2]]
    assert padic.separated(broken) == 1


def test_main_writes_the_report(tmp_path: Path) -> None:
    padic.main(['--data', str(DATA), '--out', str(tmp_path), '--curves', '389a1', '--primes', '1', '--digits', '3'])
    report = json.loads((tmp_path / 'padic.json').read_text())
    assert list(report['389a1']['primes']) == ['5']
    assert report['389a1']['basis'] == [['0', '-1'], ['1', '-1']]
