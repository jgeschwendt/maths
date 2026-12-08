import math
from pathlib import Path

import numpy as np

from learn.cremona import parse
from learn.curve import primes, reduced_tau, sample

LINES = (Path(__file__).parent / 'allgens.txt').read_text().splitlines()
CURVES = {c.label: c for c in map(parse, LINES)}
PS = primes(25)


def test_37a1_inputs_are_its_l_side() -> None:
    s = sample(CURVES['37a1'], PS)
    # LMFDB 37.a: a2..a11 = −2, −3, −2, −1, −5; root number −1 at rank 1
    assert s.ap[:5].tolist() == [-2, -3, -2, -1, -5]
    assert s.geometry[0] == math.log(37)
    assert s.geometry[1] == -1
    assert s.geometry[2] == 1
    assert abs(math.exp(s.geometry[3]) - 2.9934586462319596) < 1e-12
    assert s.geometry[4] == 1
    assert s.rank == 1
    assert s.components == (1,)
    assert s.target[0] <= 1 / 2
    assert s.orbit.shape == (2, 1)
    assert s.check < 1e-9


def test_every_fixture_curve_of_rank_one_or_two_agrees_with_carlson() -> None:
    for c in CURVES.values():
        if c.rank in {1, 2}:
            s = sample(c, PS)
            assert s.check < 1e-9, c.label
            assert s.orbit.shape[1] == c.rank
            assert len(s.target) == c.rank


def test_1088j1_has_its_torsion_translates_in_the_orbit() -> None:
    s = sample(CURVES['1088j1'], PS)
    assert s.rank == 2
    assert len(s.orbit) == 8  # 2 bases × 2 × 2 torsion translates
    assert any(np.allclose(o, s.target) for o in s.orbit)


def test_reduced_tau_lands_in_the_fundamental_domain() -> None:
    corner = complex(-0.5, math.sqrt(3) / 2)
    assert abs(abs(reduced_tau(corner)) - 1) < 1e-12
    tau = reduced_tau(complex(0.3, -0.2))
    assert abs(tau.real) <= 1 / 2
    assert abs(tau) >= 1
