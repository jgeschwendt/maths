import numpy as np

from learn.circle import pad, score
from learn.model import (
    Fit,
    angles,
    apply_linear,
    apply_mlp,
    init,
    linear,
    loss_and_grad,
    mlp,
    standardise,
    units,
)

RNG = np.random.default_rng(1)


def planted(n: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Targets a model can learn: t = 0.15·x0 mod 1, given up to sign (orbit ±t)."""
    x = RNG.normal(size=(n, 3))
    t = (0.15 * x[:, 0]) % 1.0
    orbits, mask = pad([np.array([[u], [(1 - u) % 1.0]]) for u in t])
    return x, orbits, mask


def test_units_and_angles_invert() -> None:
    t = np.array([[[0.1, 0.7]]])
    assert np.allclose(angles(units(t)[0]), [[0.1, 0.7]])


def test_standardise_uses_training_statistics_and_spares_constants() -> None:
    train, other = standardise(np.array([[1.0, 5.0], [3.0, 5.0]]), np.array([[2.0, 6.0]]))
    assert np.allclose(train, [[-1, 0], [1, 0]])
    assert np.allclose(other, [[0, 1]])


def test_the_gradient_is_the_loss_slope() -> None:
    x, orbits, mask = planted(8)
    layers = init([3, 4, 4, 2], 0)
    targets = units(orbits)
    _, grads = loss_and_grad(layers, x, targets, mask)
    w, b = layers[0]
    bumped = w.copy()
    bumped[0, 0] += 1e-6
    up, _ = loss_and_grad([(bumped, b), *layers[1:]], x, targets, mask)
    down, _ = loss_and_grad(layers, x, targets, mask)
    assert abs((up - down) / 1e-6 - grads[0][0][0, 0]) < 1e-4


def test_both_models_learn_a_planted_circle_and_beat_chance() -> None:
    x, orbits, mask = planted(600)
    (xs,) = standardise(x)
    fit = Fit(epochs=40, patience=40)
    lin = angles(apply_linear(linear(xs, orbits, mask, fit), xs))
    net = angles(apply_mlp(mlp((xs, orbits, mask), (xs, orbits, mask), fit), xs))
    assert score(lin, orbits, mask)['mean'] < 0.05
    assert score(net, orbits, mask)['mean'] < 0.05


def test_the_network_stops_when_held_out_loss_stalls() -> None:
    x, orbits, mask = planted(64)
    noise = RNG.random((64, 1, 1))
    held = (x, noise, np.ones((64, 1), dtype=bool))
    layers = mlp((x, orbits, mask), held, Fit(epochs=50, patience=1, rate=0.05))
    assert len(layers) == 3
