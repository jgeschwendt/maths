from kolyvagin.forms import beta, classes, heegner_forms, reduce


def test_reduce_lands_on_the_reduced_representative() -> None:
    assert reduce((1556, -1001, 161)) == (2, 1, 8)
    assert reduce((5, 6, 2)) == (1, 0, 1)  # B moved into (−A, A], A and C swapped, B moved again
    assert reduce((3, -2, 3)) == (3, 2, 3)  # A = C forces B ≥ 0


def test_class_numbers_match_the_tables() -> None:
    # h(−7) = 1, h(−63) = 4 = 3 + 1, h(−175) = 6, h(−20) = 2 (Cohen, Table B.1)
    assert [len(classes(d)) for d in (-7, -63, -175, -20)] == [1, 4, 6, 2]


def test_heegner_forms_of_conductor_3_on_389() -> None:
    # β = 185: 185² + 7 = 22·1556; the four classes of −63, each with 389 | A and B ≡ 3β (mod 778)
    assert beta(389, -7) == 185
    forms = heegner_forms(389, -7, 3)
    assert forms == [(778, -223, 16), (389, -223, 32), (1556, -1001, 161), (778, 555, 99)]
    assert [reduce(f) for f in forms] == classes(-63)
    assert all(a % 389 == 0 and (b - 3 * 185) % 778 == 0 and b * b - 4 * a * c == -63 for a, b, c in forms)
