import numpy as np

from learn.circle import aligned, best_constant, chance, distance, nearest, pad, score


def test_distance_wraps() -> None:
    assert np.allclose(distance(np.array([0.05, 0.5, 0.3]), np.array([0.95, 0.0, 0.3])), [0.1, 0.5, 0.0])


def test_pad_masks_the_short_orbits() -> None:
    orbits, mask = pad([np.array([[0.1]]), np.array([[0.2], [0.8]])])
    assert orbits.shape == (2, 2, 1)
    assert mask.tolist() == [[True, False], [True, True]]


def test_a_guess_is_scored_against_the_nearest_member() -> None:
    orbits, mask = pad([np.array([[0.1], [0.9]]), np.array([[0.5]])])
    guess = np.array([[0.88], [0.0]])
    mean, worst = nearest(guess, orbits, mask)
    assert np.allclose(mean, [0.02, 0.5])
    assert np.allclose(worst, [0.02, 0.5])
    assert np.allclose(aligned(guess, orbits, mask), [[0.9], [0.5]])
    s = score(guess, orbits, mask)
    assert np.isclose(s['mean'], 0.26)
    assert s['within'] == 0.5


def test_chance_is_a_quarter_for_one_mark_and_an_eighth_for_two() -> None:
    one, mask1 = pad([np.array([[0.3]])] * 2000)
    two, mask2 = pad([np.array([[0.25], [0.75]])] * 2000)
    assert abs(chance(one, mask1, 5, 0)['mean'] - 0.25) < 0.01
    assert abs(chance(two, mask2, 5, 0)['mean'] - 0.125) < 0.01


def test_rank_two_distance_is_the_mean_of_the_coordinates() -> None:
    orbits, mask = pad([np.array([[0.1, 0.2]])])
    assert np.allclose(nearest(np.array([[0.2, 0.2]]), orbits, mask)[0], [0.05])


def test_best_constant_finds_the_crowded_spot() -> None:
    orbits, mask = pad([np.array([[0.3]])] * 5 + [np.array([[0.7]])])
    assert np.allclose(best_constant(orbits, mask, 10), [0.3])
