import json
from pathlib import Path

import cypari2
import pytest

from kolyvagin import kato, run
from kolyvagin.heegner import pari


def test_the_basis_spans_cremonas_lattice() -> None:
    assert str(pari.elladd(kato.E, *kato.BASIS)) == '[1, 0]'
    saturated = pari.ellsaturation(kato.E, list(kato.BASIS), 100)
    ratio = pari.matdet(pari.ellheightmatrix(kato.E, saturated)) / pari.matdet(
        pari.ellheightmatrix(kato.E, list(kato.BASIS)),
    )
    assert abs(float(ratio) - 1) < 1e-12


def test_pari_takes_the_log_only_on_the_formal_group() -> None:
    for x, message in zip(kato.BASIS, ('impossible inverse', 'not in the kernel of reduction'), strict=True):
        with pytest.raises(cypari2.PariError, match=message):
            pari.ellpadiclog(kato.E, 11, 5, x)


def test_kappas_line_both_ways_and_as_the_local_kernel() -> None:
    found = {p: kato.line(p) for p in kato.PS}
    assert {p: kato.residue(pari(f['ratio']), p) for p, f in found.items()} == {5: 3, 7: 5, 11: 8, 13: 6}
    assert {p: f['kappa'] for p, f in found.items()} == {5: '1:2', 7: '1:2', 11: '1:3', 13: '1:7'}
    assert all(f['local'] == f['kappa'] and f['agree'] >= 4 and f['card'] % p for p, f in found.items())


def test_the_first_shadows_at_11_and_the_kolyvagin_primes_among_them() -> None:
    shadows = kato.census(11, 0, 3000)
    assert shadows == [(373, '1:9'), (593, '1:7'), (2111, '1:2'), (2221, '1:9'), (2749, '1:5')]
    inert = [ell for ell, _ in shadows if int(pari.kronecker(-7, ell)) == -1]
    assert inert == run.kolyvagin_primes(kato.E, -7, 11, 3000, 389 * 7)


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


def test_main_writes_the_report(tmp_path: Path) -> None:
    kato.main(['--out', str(tmp_path), '--ps', '11', '--windows', '0:2500,2500:3000', '--workers', '1'])
    report = json.loads((tmp_path / 'kato.json').read_text())
    eleven = report['p']['11']
    assert (report['curve'], report['basis'], eleven['kappa']) == ('389a1', ['[0, 0]', '[-1, 1]'], '1:3')
    assert [(c['window'], c['primes']) for c in eleven['census']] == [([0, 2500], 4), ([2500, 3000], 1)]
    assert eleven['census'][0]['fields']['-7']['counts'][8] == 1  # 593, on P + 7Q
    assert report['combined'][0] == {
        'window': [0, 2500],
        'z': eleven['census'][0]['z'],
        'z_p': eleven['census'][0]['z_p'],
    }
    assert kato.combined([1.0, 1.0, 1.0, 1.0])['z'] == 2.0
