import math

import numpy as np
import pytest

from learn.curve import pari
from learn.torus import (
    canonical_rank2,
    carlson_rf,
    elliptic_log,
    orbit_rank1,
    orbit_rank2,
    real_period,
    reduce,
    reduced_bases,
    roots,
    to_circle,
    torsion_group,
)

E389 = (0, 1, 1, -2, 0)
# ĥ(P), ĥ(Q) and ⟨P, Q⟩ for P = (0, 0), Q = (1, 0) on 389a1, from this repo's bsd/height.ts (Tate's series)
H389 = np.array([[0.32700077365160574, 0.05852267484487736], [0.05852267484487736, 0.476711659343742]])


def pari_position(ainvs: tuple[int, int, int, int, int], point: list[int]) -> tuple[float, int]:
    e = pari.ellinit(list(ainvs))
    z = complex(pari.ellpointtoz(e, point))
    return to_circle(z, float(e.omega()[0]), complex(e.omega()[1]))


def test_carlson_rf_at_known_values() -> None:
    # R_F(1, 2, 0) = 1.3110287771461 (Carlson, Numer. Algorithms 1995, test values)
    assert abs(carlson_rf(1, 2, 0) - 1.3110287771461) < 1e-12
    assert abs(carlson_rf(1, 1, 1) - 1) < 1e-15


def test_roots_ordered_and_split_even_when_nearly_double() -> None:
    e1, e2, e3 = roots((0, 0, 0, -1, 0))
    assert (e1, e2, e3) == (1, 0, -1)
    _, e2, e3 = roots((0, 0, 1, -1, 0))
    assert e2.imag == e3.imag == 0
    assert e2.real > e3.real
    # 1890g1: a pair 1.6e-4 apart near 271, Δ < 0, as PARI's E.roots gives it
    e1, e2, e3 = roots((1, -1, 0, -219945, 39757665))
    assert abs(e1 + 541.28508658258595) < 1e-10
    assert abs(e2 - complex(271.01754329129298, 8.1530148689561915e-5)) < 1e-10
    assert e3 == e2.conjugate()


def test_real_period_matches_pari() -> None:
    # 1890g1's near-double root costs digits: 1e-10 relative there, 1e-14 elsewhere
    for ainvs in [E389, (0, -1, 1, -10, -20), (1, -1, 0, -219945, 39757665)]:
        w1 = float(pari.ellinit(list(ainvs)).omega()[0])
        assert abs(real_period(ainvs) / w1 - 1) < 1e-9


def test_carlsons_log_matches_paris_agm_on_both_components() -> None:
    cases = [
        (E389, [0, 0]),  # on the egg
        (E389, [1, 0]),
        (E389, [-1, 1]),
        ((0, -1, 1, -10, -20), [5, 5]),  # Δ < 0, one component
        ((1, 0, 0, -1, 0), [0, 0]),  # 2-torsion on the egg
        (
            (1, -1, 0, -982409, -374543312),
            [-572, 286],
        ),  # 1045b1: 2-torsion beside a near-double root
    ]
    for ainvs, point in cases:
        t, c = pari_position(ainvs, point)
        mine, side = elliptic_log(ainvs, (float(point[0]), float(point[1])))
        assert side == c
        assert min(abs(mine - t), 1 - abs(mine - t)) < 1e-9


def test_the_egg_convention_is_a_homomorphism() -> None:
    # P = (0, 0) on 389a1 is on the egg; 2P is on the identity component at twice the position
    t, c = pari_position(E389, [0, 0])
    double = pari.elladd(pari.ellinit(list(E389)), [0, 0], [0, 0])
    t2, c2 = pari_position(E389, [double[0], double[1]])
    assert (c, c2) == (1, 0)
    assert min(abs(2 * t - t2) % 1, 1 - abs(2 * t - t2) % 1) < 1e-12


def test_a_two_torsion_point_at_the_least_root_sits_at_the_half_period() -> None:
    assert elliptic_log((0, 0, 0, -1, 0), (-1.0, 0.0)) == (0.0, 1)


def test_a_point_off_the_real_locus_raises() -> None:
    with pytest.raises(ValueError, match='not a real point'):
        to_circle(complex(0.1, 0.3), 1.0, complex(0, 1.0))


def test_11a1s_five_torsion_sits_at_fifths() -> None:
    t, c = pari_position((0, -1, 1, -10, -20), [5, 5])
    assert c == 0
    assert abs(t - 3 / 5) < 1e-12
    group = torsion_group([(t, c)], (5,))
    assert sorted(round(u, 9) for u, _ in group) == [0, 0.2, 0.4, 0.6, 0.8]


def test_a_rank_one_orbit_is_plus_minus_p_plus_torsion() -> None:
    orbit = orbit_rank1((0.1, 0), torsion_group([(0.5, 1)], (2,)))
    assert np.allclose(orbit, [0.1, 0.4, 0.6, 0.9])


def test_389a1_basis_is_already_reduced_and_pari_agrees_with_height_ts() -> None:
    h = pari.ellheightmatrix(pari.ellinit(list(E389)), [[0, 0], [1, 0]])
    assert np.allclose([[float(h[i, j]) for j in range(2)] for i in range(2)], H389, atol=1e-12)
    assert reduce(H389) == ((1, 0), (0, 1))
    assert sorted(reduced_bases(H389)) == [((-1, 0), (0, -1)), ((1, 0), (0, 1))]
    p, q = pari_position(E389, [0, 0]), pari_position(E389, [1, 0])
    assert canonical_rank2(H389, p, q) == (p, q)
    assert orbit_rank2(H389, p, q, [(0.0, 0)]).shape == (2, 2)


def test_reduction_undoes_a_change_of_basis() -> None:
    # (P, Q + 3P) and (Q, P) reduce to (P, Q), and (P, −Q) to it as well once the sign rule fixes ⟨P, Q⟩ ≥ 0
    for change in [((1, 0), (3, 1)), ((0, 1), (1, 0)), ((1, 0), (0, -1))]:
        m = np.array(change)
        h = m @ H389 @ m.T
        rows = np.array(reduce(h)) @ m
        assert sorted(map(tuple, rows)) in ([(0, 1), (1, 0)], [(0, -1), (-1, 0)])


def test_symmetric_lattices_have_every_equally_reduced_basis() -> None:
    assert len(reduced_bases(np.array([[1.0, 0.0], [0.0, 1.0]]))) == 8
    assert len(reduced_bases(np.array([[2.0, 1.0], [1.0, 2.0]]))) == 12


def test_canonical_rank2_keeps_t_p_at_most_a_half() -> None:
    (tp, _), _ = canonical_rank2(H389, (0.8, 0), (0.3, 0))
    assert tp == pytest.approx(0.2)
    assert math.isclose(canonical_rank2(H389, (0.8, 0), (0.3, 0))[1][0], 0.7)
