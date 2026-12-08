from kolyvagin.fp import kernel, line, normalise, solutions


def test_solutions_satisfy_every_row() -> None:
    # 2a + b = 1 and a + b = 0 over F_3: a = 1, b = 2
    assert solutions([(2, 1, 1), (1, 1, 0)], 3) == [(1, 2)]
    assert solutions([(0, 0, 1)], 3) == []
    assert len(solutions([(0, 0, 0)], 2)) == 4


def test_normalise_scales_the_first_nonzero_coordinate_to_one() -> None:
    assert normalise((2, 3), 5) == (1, 4)
    assert normalise((0, 2), 3) == (0, 1)
    assert normalise((0, 0), 7) is None


def test_a_kernel_of_p_elements_is_a_line() -> None:
    k = kernel(lambda c: (c[0] + c[1]) % 3 == 0, 3)
    assert k == [(0, 0), (1, 2), (2, 1)]
    assert line(k, 3) == (1, 2)
    assert line(kernel(lambda _: True, 3), 3) is None
