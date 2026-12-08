import json
from pathlib import Path

import pytest

from kolyvagin import run, stein
from learn.cremona import parse

DATA = Path(__file__).parent / 'allgens.txt'
LINE = next(line for line in DATA.read_text().splitlines() if parse(line).label == '389a1')


def test_discriminants_and_kolyvagin_primes_for_389a1() -> None:
    # −8 fails the Heegner hypothesis at 389; −7, −11, −19 hold it, and E^D has rank 1 for each
    assert run.heegner_discriminants(LINE, 3) == [-7, -11, -19]
    e = run.context(LINE, -7).e
    assert run.kolyvagin_primes(e, -7, 3, 60, 389 * 7) == [5, 17, 41, 59]
    assert run.kolyvagin_primes(e, -7, 2, 20, 389 * 7) == [3, 17]


def test_a_cached_case_is_computed_once(tmp_path: Path) -> None:
    path = tmp_path / 'case.json'
    first = run.cached(path, LINE, -7, 3, [2])
    path.write_text(json.dumps(first | {'seconds': -1}))
    assert run.cached(path, LINE, -7, 3, [2])['seconds'] == -1  # read back, not recomputed
    row = run.rows(LINE, -7, 3, first)[0].split('\t')
    assert row[-1] == '1'  # |Sha(E^D)| for D = −7, as BSD predicts it
    assert row[:10] == [
        '389a1',
        '-7',
        '3',
        '2',
        '1:0',
        '1:0',
        '1:0',
        '0',
        '1:0',
        '1',
    ]


def test_rows_mark_a_class_left_undetermined() -> None:
    result = {
        'degree': 8,
        'digits': 40,
        'seconds': 0,
        'p': {
            '3': {
                'kernel': None,
                'predicted': None,
                'primes': 2,
                'solutions': [[0, 0], [1, 1], [2, 2]],
                'traces_vanish': True,
                'twist_dies': False,
            }
        },
    }
    assert run.rows(LINE, -7, 5, result)[0].split('\t')[4:10] == ['3 solutions', '?', 'none', '0', '0', '0']


def test_steins_published_classes_meet_the_prediction(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(stein, 'TABLE_8_3', stein.TABLE_8_3[:1])  # 389a1, D = −7, q = 3
    monkeypatch.setattr(stein, 'TABLE_8_2', tuple(r for r in stein.TABLE_8_2 if (r.curve, r.d) == ('389a1', -7)))
    rows = run.stein_rows({'389a1': LINE}, {'389a1'})
    entries = sum(map(len, stein.TABLE_8_3[0].lines.values())) + sum(len(r.zero + r.nonzero) for r in stein.TABLE_8_2)
    assert len(rows) == entries
    assert all(r.endswith('\t1') for r in rows)
    assert run.consistent(rows) == {'389a1 -7 3 5,17': True}


def test_a_printed_line_split_over_two_predictions_is_inconsistent() -> None:
    row = 'E\t-7\t3\t8.3\t5,17\t{c}\t1:0\tnone\t0\t{line}\t1'
    rows = [row.format(c=5, line='1:0'), row.format(c=7, line='1:1'), 'E\t-7\t3\t8.2\t5\t11\tz=0\t0\t0\t0\t1']
    assert run.consistent(rows) == {'E -7 3 5,17': False}


def test_main_writes_the_tables(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(stein, 'TABLE_8_3', stein.TABLE_8_3[:1])
    monkeypatch.setattr(stein, 'TABLE_8_2', ())
    cache = tmp_path / 'cache'
    cache.mkdir()
    for ell, ps in ((3, [2]), (5, [3])):
        run.cached(cache / f'389a1_7_{ell}.json', LINE, -7, ell, ps)
    run.main(
        [
            '--data',
            str(DATA),
            '--out',
            str(tmp_path / 'out'),
            '--cache',
            str(cache),
            '--curves',
            '389a1:6',
            '--discriminants',
            '1',
            '--stein',
            '389a1',
            '--workers',
            '1',
        ]
    )
    summary = json.loads((tmp_path / 'out' / 'summary.json').read_text())
    assert summary['classes'] == summary['classes_matching'] == 2
    assert summary['stein_entries'] == summary['stein_matching']
    run.main(
        [
            '--data',
            str(DATA),
            '--out',
            str(tmp_path / 'bare'),
            '--cache',
            str(cache),
            '--curves',
            '389a1:6',
            '--discriminants',
            '1',
            '--stein',
            '',
            '--workers',
            '1',
        ]
    )
    assert not (tmp_path / 'bare' / 'stein.tsv').exists()
