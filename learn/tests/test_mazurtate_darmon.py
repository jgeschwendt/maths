import copy
import dataclasses
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

import cypari2
import pytest

from kolyvagin import heegner
from mazurtate import darmon, leading
from mazurtate.leading import pari

C8 = ('433a1', -11, 5)  # Darmon's identity at 19·29, both fields under 210 digits
PRIMES = {19: (23, 9, 1), 29: (71, 3, 5)}  # σ₁ trivial at 29 and σ₂ at 19, as `artin` picks them
SINGLE = ('433a1', -11, 5, 19, (3, 1, 1))  # the census leg at ℓ = 19 asks nothing at a second prime


@pytest.fixture(scope='module')
def legs(tmp_path_factory: pytest.TempPathFactory) -> tuple[darmon.Leg, darmon.Leg]:
    # by spawn, each side in a fresh child as a run computes it: ffprimroot's log base, and so each raw log, moves
    # with PARI's random state, which the suite's earlier tests advance in this process
    cache = tmp_path_factory.mktemp('legs')
    return darmon.spawn((*C8, 19, PRIMES[19]), cache, 60), darmon.spawn((*C8, 29, PRIMES[29]), cache, 60)


@pytest.fixture(scope='module')
def case() -> dict[str, Any]:
    found: dict[str, Any] = next(c for c in darmon.registered()['apart']['cases'] if c['id'] == 'c8')
    return found


def test_the_registration_keeps_every_case_and_its_date() -> None:
    reg = darmon.registered()
    assert [len(reg[s]['cases']) for s in darmon.SETS] == [9, 8, 8, 9, 6, 4]
    assert len(reg['census']['cases']) == 74
    assert reg['census']['cap']['seconds'] == 120
    assert all(reg[s]['written'].startswith('2026-12-') for s in ('census', *darmon.SETS))
    assert reg['scale']['hypotheses']['H2'] == 'F = 1/(4 iA^2)'
    assert reg['tamagawa']['hypotheses']['H_m2'].startswith('F = m^2/(4 iA^2)')
    ids = [c['id'] for s in darmon.SETS for c in reg[s]['cases']]
    assert len(ids) == len(set(ids))
    assert set(darmon.NOT_RUN) <= set(ids)


def test_the_world_the_artin_primes_and_the_rival_scales() -> None:
    w = darmon.world('433a1', -11)
    assert (w.index, w.c_tw, w.sha, w.tamagawa) == (2, 2, 1, 1)  # as registered for t5, same (curve, D)
    assert darmon.artin(w, 19, 5, 29) == PRIMES[19]
    assert darmon.artin(w, 29, 5, 19) == PRIMES[29]
    assert darmon.artin(w, 19, 5) == SINGLE[4]
    for t in darmon.registered()['scale']['cases']:  # each registered value, read times 4
        found = darmon.scale(t['iA'], t['c_tw'], 1, t['p'])
        pred = t['pred'] | {'Hm2': t['pred']['H2']}  # m = 1 on every scale curve
        assert found == {h: 4 * v % t['p'] for h, v in pred.items()}
    for t in darmon.registered()['tamagawa']['cases']:
        assert darmon.scale(t['iA'], 0, t['m'], t['p'])['Hm2'] == 4 * t['pred']['H_m2'] % t['p']
    f = darmon.ideal_form(23, 9, 1, -11, 19)
    assert int(pari.qfbred(f)[0]) > 0
    assert (int(f[1]) ** 2 - int(f[0]) * int(f[2]) * 4) == -11 * 19**2


def test_d_is_the_square_root_of_the_denominator_ideal() -> None:
    # over K, d(kP) for P in E(Q) is ±d, d² = denom x(kP), as leading.d reads it over Q: 1, 3, 11, 38 on 389a1
    bnf = pari('bnfinit(t^2 + 7, 1)')
    e = pari.ellinit([0, 1, 1, -2, 0])
    points = [pari.ellmul(e, pari([0, 0]), k) for k in range(2, 6)]
    assert [abs(int(pari.lift(pari('darmon_d')(bnf, x)))) for x in points] == [leading.d(x) for x in points]
    assert [leading.d(x) for x in points] == [1, 3, 11, 38]
    with pytest.raises(cypari2.PariError, match='not a square'):  # 2 splits in K: (1/2) has exponents 1 and 1
        pari('darmon_d')(bnf, pari('[1/2, 0]'))


def test_c8_agrees_and_its_controls_fail(legs: tuple[darmon.Leg, darmon.Leg], case: dict[str, Any]) -> None:
    out = darmon.evaluate(case, legs)
    assert out['zp'] == [[1, 3], [0, 2]]
    assert out['w'] == [[1, 3], [0, 3]]
    assert out['f'] == {'x1^2': [4], 'x1x2': [4], 'x2^2': [4]}  # m²/iA² = 1/4
    assert (out['verdict'], out['predicted'], out['eps']) == ('agree', 4, [1])
    assert (out['m'], out['survives']) == (1, ['H1', 'H2', 'H6', 'Hm2'])
    assert (out['flip'], out['swap']) == (False, False)
    # 5 splits in Q(√−11), but a₅ = −4: E(F₅) has 10 points, so Castella–Sano's (e) fails
    assert out['castella_sano'] == {'a_ordinary': True, 'd_split': True, 'e_not_anomalous': False, 'g_ramified': True}
    assert darmon.scramble(case, legs) == {'affine_fail': 0, 'affine_pass': 20, 'other_fail': 100, 'other_pass': 0}


def test_castella_sano_a_asks_good_reduction_at_p() -> None:
    # 7 | 707, nonsplit I2 with a₇ = −1: ordinary by a_p alone, but (a) asks good ordinary reduction
    w = darmon.world('707a1', -19)
    rest = {'d_split': True, 'e_not_anomalous': True, 'g_ramified': True}
    assert darmon.hypotheses(w, 7) == {'a_ordinary': False} | rest
    assert darmon.hypotheses(w, 5)['a_ordinary']


def test_a_case_is_invalid_capped_degenerate_or_disagrees(
    legs: tuple[darmon.Leg, darmon.Leg], case: dict[str, Any]
) -> None:
    assert darmon.evaluate(case, ({'cap': 9}, legs[1]))['verdict'] == 'cap'
    shaky = copy.deepcopy(legs)
    shaky[1]['pairing']['majority'] = False
    shaky[0]['rows'][0]['lam'][1] += 1  # the trace no longer vanishes there
    assert darmon.evaluate(case, shaky)['problems'] == ['class at l1', 'pairing at l2']
    flat = copy.deepcopy(legs)
    flat[1]['pairing']['modes'] = [0, 0, 0]
    for r in flat[1]['rows']:
        r['lam'] = [0] * 5  # both sides 0 at ℓ₂: x₂² and x₁x₂ fix no F
    assert darmon.evaluate(case, flat)['verdict'] == 'degenerate'
    turned = copy.deepcopy(legs)
    turned[1]['pairing']['modes'] = [0, 1, 1]  # W₂ along P, not Q
    assert darmon.evaluate(case, turned)['verdict'] == 'disagree'


def test_single_prime_outcomes(legs: tuple[darmon.Leg, darmon.Leg]) -> None:
    good = legs[0]
    assert darmon.outcome(good, 5) == {'line': [1, 3], 'outcome': 'agree', 'w': [1, 3], 'z': [3, 4]}
    assert darmon.outcome({'cap': 1}, 5) == {'outcome': 'cap'}
    broken = copy.deepcopy(good)
    broken['rows'] = broken['rows'][:1]  # one row leaves the class undetermined
    assert darmon.outcome(broken, 5) == {'outcome': 'class undetermined'}
    shaky = copy.deepcopy(good) | {'pairing': good['pairing'] | {'additive': False}}
    assert darmon.outcome(shaky, 5)['outcome'] == 'pairing not robust'
    zero = copy.deepcopy(good)
    zero['pairing']['modes'] = [0, 0, 0]
    for r in zero['rows']:
        r['lam'] = [0] * 5
    assert darmon.outcome(zero, 5)['outcome'] == 'zero'
    off = copy.deepcopy(good)
    off['pairing']['modes'] = [1, 0, 1]
    assert darmon.outcome(off, 5)['outcome'] == 'disagree'
    rows = [{'curve': '433a1', 'd': -8, 'ell': 5, 'p': 3}, {'curve': '433a1', 'd': -11, 'ell': 19, 'p': 5}] * 2
    found = darmon.census(rows, [zero, good, {'cap': 1}, good])
    assert found['counts'] == {'agree': 2, 'cap': 1, 'zero': 1}
    assert found['zeros_by_d']['-8'] == {'cases': 1, 'expected': 0.11, 'p_value': 0.111, 'zeros': 1}
    assert darmon.tail([0.5, 0.5], 1) == 0.75


def test_l_and_sigma_are_refused_when_not_found(monkeypatch: pytest.MonkeyPatch) -> None:
    w = darmon.world('433a1', -11)
    f = darmon.ideal_form(23, 9, 1, -11, 19)
    labels = {str(darmon.KEY(pari.qfbpow(f, -k), 4)): k for k in range(5)}
    layer = darmon.field(w, 19, 5, labels)
    with pytest.raises(ValueError, match='sigma not identified'):
        darmon.identify(dataclasses.replace(layer, points={0: layer.points[0], 1: pari([1, 2])}))
    monkeypatch.setattr(darmon, 'RUNAWAY', 10)
    with pytest.raises(RuntimeError, match='not recognised'):
        darmon.field(w, 19, 5, labels)


def test_rows_read_primes_where_the_p_part_is_not_cyclic(monkeypatch: pytest.MonkeyPatch) -> None:
    # CM by Z[ω] with 11 inert there: 11 | #E(F_q) at an ordinary q puts all of E[11] in E(F_q), and a supersingular q
    # split in Q(√−11) never has 11 | q + 1. No usable q has a cyclic 11-part; rows looped forever on such a curve.
    w = darmon.world('cm8649', -11)
    assert (w.index, w.sha, w.tamagawa) == (2, 1, 2)
    ek = pari.ellinit(w.e[:5], w.bnf)
    point = pari.elladd(ek, w.basis[0], w.r)  # y_L = P + R on L = K, σ the identity
    z = pari('t^2 + 11')
    layer = darmon.Layer(autos=pari([]), digits=0, points={}, x=point[0], y=point[1], z=z)
    monkeypatch.setattr(darmon, 'ROWS', 4)
    monkeypatch.setattr(darmon, 'QMAX', 10**5)
    found = darmon.rows(w, layer, pari.Mod(pari('t'), z), 11)
    assert len(found) == 4
    # rows reads √−11 in L as nfroots' first root, −t here, and R is anti-invariant: P + R reads as P − R
    assert darmon.solve(found, lambda r: r['lam'][0], 11) == [(1, 0, 10)]
    assert any(len(heegner.GROUP(pari.ellinit(w.e, r['q']))[1]) == 2 for r in found)  # not cyclic
    monkeypatch.setattr(darmon, 'QMAX', 100)
    with pytest.raises(RuntimeError, match='rows below q = 100'):
        darmon.rows(w, layer, pari.Mod(pari('t'), z), 11)


def test_a_pairing_from_older_code_is_never_served(tmp_path: Path, legs: tuple[darmon.Leg, darmon.Leg]) -> None:
    # before b653f7e d(T)² stood for d(T) and every log doubled; the cache, keyed by name, served those as current.
    # Neither a pairing inside the class side's file nor one stored under another digest is read.
    job = (*C8, 19, PRIMES[19])
    path = tmp_path / f'{darmon.key(*job)}.json'
    stale = copy.deepcopy(legs[0])
    stale['pairing']['modes'] = [2 * m % 5 for m in stale['pairing']['modes']]
    path.write_text(json.dumps(stale))
    path.with_suffix('.pairing.json').write_text(json.dumps({'code': 'older', 'pairing': stale['pairing']}))
    assert darmon.spawn(job, tmp_path, 60) == legs[0]
    assert json.loads(path.with_suffix('.pairing.json').read_text()) == {
        'code': darmon.CODE,
        'pairing': legs[0]['pairing'],
    }
    assert darmon.spawn(job, tmp_path, 60) == legs[0]  # now under this digest, read back as stored
    # the class side, uncapped here: each row's functional moves with the random state too, its class does not
    assert darmon.klass(darmon.leg(job), 5) == darmon.klass(legs[0], 5) == (3, 4)


def test_the_digest_covers_every_module_darmon_imports_from_learn() -> None:
    # a fresh interpreter, so only what darmon itself imports is loaded
    probe = 'import sys, mazurtate.darmon; print(*(getattr(m, "__file__", None) or "" for m in sys.modules.values()))'
    found = subprocess.run([sys.executable, '-c', probe], check=True, cwd=darmon.LEARN, stdout=subprocess.PIPE)  # noqa: S603 — argv built here
    files = [Path(f) for f in found.stdout.decode().split()]
    ours = {
        f.relative_to(darmon.LEARN).as_posix()
        for f in files
        if f.is_relative_to(darmon.LEARN) and not f.is_relative_to(sys.prefix)  # the venv, pinned by uv.lock
    }
    assert 'mazurtate/darmon.py' in ours
    assert ours <= set(darmon.SOURCES)


def test_main_writes_every_case_from_the_cache(tmp_path: Path, legs: tuple[darmon.Leg, darmon.Leg]) -> None:
    cache = tmp_path / 'cache'
    cache.mkdir()
    for ell, found in zip((19, 29), legs, strict=True):
        path = cache / f'{darmon.key(*C8, ell, PRIMES[ell])}.json'
        path.write_text(json.dumps({k: v for k, v in found.items() if k != 'pairing'}))
        path.with_suffix('.pairing.json').write_text(json.dumps({'code': darmon.CODE, 'pairing': found['pairing']}))
    # a cap far past the suite's own CPU time: the limit is real, but never reached here
    darmon.main(['--leg', json.dumps(SINGLE), '--cap', '100000', '--out', str(cache / f'{darmon.key(*SINGLE)}.json')])
    darmon.main(['--pairing', json.dumps(SINGLE), '--out', str(cache / f'{darmon.key(*SINGLE)}.pairing.json')])
    darmon.main(['--only', 'c5,c8,433a1 -11 19', '--out', str(tmp_path), '--cache', str(cache), '--workers', '2'])
    out = json.loads((tmp_path / 'darmon.json').read_text())
    assert [(c['id'], c['verdict'], c['set']) for c in out['cases']] == [
        ('c5', 'not run', 'apart'),  # registered, never computed: nothing is spawned for it
        ('c8', 'agree', 'apart'),
    ]
    assert out['cases'][0]['why'] == darmon.NOT_RUN['c5']
    assert 'overrun' not in out['cases'][1]
    assert out['census']['counts'] == {'agree': 1}
    assert out['scramble']['affine_pass'] == 20
    assert out['registered']['scale']['hypotheses']['H2'] == 'F = 1/(4 iA^2)'
    darmon.main(['--only', '433a1 -11 19', '--out', str(tmp_path), '--cache', str(cache)])
    assert 'scramble' not in json.loads((tmp_path / 'darmon.json').read_text())


def test_a_leg_runs_in_a_child_and_a_capped_one_is_retried_with_more(tmp_path: Path) -> None:
    slow = ('571b1', -7, 5, 59, (37, 6, 4))  # L at ℓ = 59 needs 303 digits, seconds of CPU
    assert darmon.spawn(slow, tmp_path, 1) == {'cap': 1, 'exit': -24}  # SIGXCPU
    job = ('571b1', -7, 3, 5, (37, 6, 4))
    (tmp_path / f'{darmon.key(*job)}.json').write_text(json.dumps({'cap': 1, 'exit': -24}))
    found = darmon.spawn(job, tmp_path, 60)  # capped lower before, so tried again
    assert found['digits'] == 60
    assert darmon.spawn(job, tmp_path, 60) == found
