from pathlib import Path

from kolyvagin import shadow
from learn.cremona import parse

DATA = Path(__file__).parent / 'allgens.txt'
LINE = next(line for line in DATA.read_text().splitlines() if parse(line).label == '389a1')
KOLYVAGIN = Path(__file__).parent.parent / 'kolyvagin'


def table(name: str) -> list[list[str]]:
    return [row.split('\t') for row in (KOLYVAGIN / name).read_text().splitlines()[1:]]


def test_the_lines_mod_3_in_q_sqrt_minus_7() -> None:
    assert shadow.rows(LINE, [-7], [3], 60) == ['3\t5\t0:1\t-7', '3\t17\t1:1\t-7', '3\t41\t1:1\t-7', '3\t59\t1:0\t-7']


def test_main_writes_the_table(tmp_path: Path) -> None:
    shadow.main(['--bound', '20', '--data', str(DATA), '--out', str(tmp_path)])
    assert (tmp_path / 'shadow.tsv').read_text() == (
        'p\tell\tkernel\tinert\n3\t5\t0:1\t-7,-67\n3\t17\t1:1\t-7,-11\n5\t19\t1:4\t-7,-11\n'
    )


def test_every_class_computed_on_389a1_lands_on_its_predicted_line() -> None:
    lines = {(p, ell): (kernel, inert.split(',')) for p, ell, kernel, inert in table('shadow.tsv')}
    computed = [r for r in table('classes.tsv') if r[0] == shadow.CURVE and int(r[3]) in shadow.PS]
    assert len(computed) == 12
    for _, d, ell, p, _, found, kernel, *_ in computed:
        predicted, inert = lines[p, ell]
        assert d in inert
        assert kernel == predicted  # a line in every computed case here, so no `none` beside `all` or `zero`
        assert found in {'0', predicted}
    assert sum(r[5] != '0' for r in computed) == 9
