import json
from pathlib import Path

from learn.run import is_validation, main

FIXTURE = Path(__file__).parent / 'allgens.txt'


def test_the_pipeline_writes_scores_for_both_ranks_and_reuses_its_cache(tmp_path: Path) -> None:
    data = tmp_path / 'data'
    data.mkdir()
    # two files, each with both ranks, so the per-file caches merge with orbits of different widths
    lines = FIXTURE.read_text().splitlines(keepends=True)
    low = [line for line in lines if int(line.split()[0]) < 400]
    (data / 'allgens.00000-00399').write_text(''.join(low))
    (data / 'allgens.00400-09999').write_text(''.join(line for line in lines if line not in low))
    args = ['--data', str(data), '--out', str(tmp_path / 'out'), '--primes', '20', '--workers', '2']
    args += ['--epochs', '2', '--draws', '2', '--grid', '4']
    for _ in range(2):
        main(args)
    results = json.loads((tmp_path / 'out' / 'results.json').read_text())
    assert len(list((data / 'samples-20').glob('allgens.*.npz'))) == 2
    assert results['conductor_max'] == 5077
    for rank in ('rank1', 'rank2'):
        names = set(results[rank]['scores'])
        assert names == {
            'chance',
            'constant',
            'linear',
            'mlp',
            'mlp-geometry',
            'mlp-leak',
            'shuffled',
        }
        assert results[rank]['ellog_check_max'] < 1e-9
    rows = (tmp_path / 'out' / 'positions.tsv').read_text().splitlines()
    assert rows[0] == 'rank\tmodel\tlabel\tcoordinate\ttrue\tguess'
    assert {r.split('\t')[0] for r in rows[1:]} == {'1', '2'}


def test_validation_families_are_a_tenth() -> None:
    assert 800 < sum(is_validation(f'{n}a') for n in range(10_000)) < 1200
