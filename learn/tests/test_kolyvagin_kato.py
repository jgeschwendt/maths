import json
from pathlib import Path

import cypari2
import pytest

from kolyvagin import fp, heegner, kato, run
from kolyvagin.heegner import pari


def test_each_basis_spans_cremonas_lattice() -> None:
    e, basis, _ = kato.curve('389a1')
    assert str(pari.elladd(e, *basis)) == '[1, 0]'
    for c in kato.CURVES:
        e, basis, _ = kato.curve(c)
        saturated = pari.ellsaturation(e, list(basis), 100)
        ratio = pari.matdet(pari.ellheightmatrix(e, saturated)) / pari.matdet(pari.ellheightmatrix(e, list(basis)))
        assert abs(float(ratio) - 1) < 1e-12


def test_pari_takes_the_log_only_on_the_formal_group() -> None:
    e, basis, _ = kato.curve('389a1')
    for x, message in zip(basis, ('impossible inverse', 'not in the kernel of reduction'), strict=True):
        with pytest.raises(cypari2.PariError, match=message):
            pari.ellpadiclog(e, 11, 5, x)


def test_kappas_line_both_ways_and_as_the_local_kernel() -> None:
    found = {p: kato.line('389a1', p) for p in kato.PS}
    assert {p: kato.residue(pari(f['ratio']), p) for p, f in found.items()} == {5: 3, 7: 5, 11: 8, 13: 6}
    assert {p: f['kappa'] for p, f in found.items()} == {5: '1:2', 7: '1:2', 11: '1:3', 13: '1:7'}
    assert all(f['local'] == f['kappa'] and f['agree'] >= 4 and f['admissible'] for f in found.values())


def test_the_series_free_log_keeps_its_digits_at_43() -> None:
    e, (_, q), _ = kato.curve('389a1')
    with pytest.raises(cypari2.PariError, match='nonexistent component'):
        kato.log_series_free(e, q, 43, kato.LIFT, scale=4)
    assert kato.line('389a1', 43) | {'log': None, 'ratio': None} == {
        'admissible': True,
        'agree': 7,
        'ap': 12,
        'card': 32,
        'kappa': '1:29',
        'local': '1:29',
        'log': None,
        'ratio': None,
        'valuations': [1, 1],
    }


def test_admissibility_fails_on_each_condition_the_test_names() -> None:
    assert kato.line('433a1', 5)['card'] % 5 == 0  # 10
    assert kato.line('433a1', 13)['valuations'] == [1, 2]
    assert not any(kato.line(c, p)['admissible'] for c, p in (('433a1', 5), ('433a1', 13), ('571b1', 5)))


def test_the_first_shadows_at_11_and_the_kolyvagin_primes_among_them() -> None:
    shadows = kato.census('389a1', (11,), 0, 3000)[11]
    assert shadows == [(373, '1:9'), (593, '1:7'), (2111, '1:2'), (2221, '1:9'), (2749, '1:5')]
    e, _, n = kato.curve('389a1')
    inert = [ell for ell, _ in shadows if int(pari.kronecker(-7, ell)) == -1]
    assert inert == run.kolyvagin_primes(e, -7, 11, 3000, n * 7)


def test_the_census_is_the_local_kernel_on_every_curve() -> None:
    for c in kato.CURVES:
        e, basis, _ = kato.curve(c)
        for p, shadows in kato.census(c, (5, 7, 13), 0, 20_000).items():
            local = [run.show(fp.line(heegner.local_kernel(e, basis, p, ell), p), 'all') for ell, _ in shadows]
            assert [s for _, s in shadows] == local
    assert 'all' in {s for _, s in kato.census('389a1', (5,), 0, 20_000)[5]}
    assert 389 not in dict(kato.census('389a1', (5,), 0, 400)[5])  # 5 | 390, but ℓ | N


def test_a_tally_against_one_line_in_p_plus_one() -> None:
    assert kato.lines(3) == ['0:1', '1:0', '1:1', '1:2']
    flat = kato.tally([(i, s) for i, s in enumerate(['0:1', '1:0', '1:1', '1:2', 'all'])], 3, '1:1')
    assert flat == {
        'all': 1,
        'chi2': 0.0,
        'chi2_p': 1.0,
        'counts': [1, 1, 1, 1],
        'expected': 1.0,
        'kappa': 1,
        'lines': 4,
        'z': 0.0,
        'z_p': 1.0,
    }
    tilted = kato.tally([(0, '1:1')] * 4, 3, '1:1')
    assert (tilted['chi2'], tilted['z']) == (12.0, 3.464)


def test_stouffer_two_sided_and_one_sided() -> None:
    assert kato.combined([1.0, 1.0, 1.0, 1.0]) == {'lower': 0.9772, 'z': 2.0, 'z_p': 0.0455}
    assert kato.combined([-1.645])['lower'] == 0.05


def test_the_kummer_group_at_its_largest() -> None:
    found = kato.kummer(5, 2000)
    assert (found['group'], found['predicted']) == (300_000, {'both': '2406/3125', 'one': '101/125'})
    assert found['class'] == dict.fromkeys(kato.lines(5), '4/25') | {'all': '1/25'}
    assert (found['primes'], found['trdet']['classes']) == (301, 20)
    assert found['seen']['both'] <= min(found['seen']['p'], found['seen']['q'])


def test_main_writes_the_report(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(kato, 'KUMMER', (5, 500))
    monkeypatch.setattr(kato, 'SETS', {'A': (('389a1', (11,), (3000, 6000)),), 'C': (('433a1', (5, 7), (0, 3000)),)})
    monkeypatch.setattr(kato, 'STEP', 1000)
    kato.main(['--out', str(tmp_path), '--ps', '11', '--windows', '0:2500,2500:3000', '--workers', '1'])
    report = json.loads((tmp_path / 'kato.json').read_text())
    eleven = report['p']['11']
    assert (report['curve'], report['basis'], eleven['kappa']) == ('389a1', ['[0, 0]', '[-1, 1]'], '1:3')
    assert [(c['window'], c['primes']) for c in eleven['census']] == [([0, 2500], 4), ([2500, 3000], 1)]
    assert eleven['census'][0]['fields']['-7']['counts'][8] == 1  # 593, on P + 7Q
    assert report['combined'][0] | {'lower': None} == {
        'lower': None,
        'window': [0, 2500],
        'z': eleven['census'][0]['z'],
        'z_p': eleven['census'][0]['z_p'],
    }
    replication = report['replication']
    assert {c: sorted(ps) for c, ps in replication['candidates'].items()} == {'389a1': ['11'], '433a1': ['5', '7']}
    cells = [(c['curve'], c['p'], c['window'], c['line']) for s in replication['sets'].values() for c in s['cells']]
    assert cells == [('389a1', 11, [3000, 6000], '1:3'), ('433a1', 7, [0, 3000], '1:1')]
    assert (replication['all']['cells'], replication['all']['replicated']) == (2, False)
    assert report['kummer']['bound'] == 500
