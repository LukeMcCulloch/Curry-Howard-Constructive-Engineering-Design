"""Exact two-pair example from design-for-certification.md. Python 3, no dependencies."""
from fractions import Fraction as Q

HALF = Q(1, 2)
LIMIT = Q(101, 100)
ZERO = ((0, 0), (0, 0))


def rank(h):
    (a, b), (c, d) = h
    if a * d != b * c:
        return 2
    return int(any((a, b, c, d)))


def energy_bounds(areas, h):
    """Construct equilibrated forces and sum twice the complementary energy."""
    if len(areas) != 2 or len(h) != 2 or any(len(row) != 2 for row in h):
        raise ValueError("Expected two area fractions and a 2 by 2 correction")
    for value in (*areas, *h[0], *h[1]):
        if type(value) not in (int, Q):
            raise TypeError("Use integers or fractions")
    if not all(0 < x < 1 for x in areas):
        raise ValueError("Each member needs positive area")
    bounds = []
    for j in range(2):
        energy = Q(0)
        for i, x in enumerate(areas):
            baseline = HALF if i == j else Q(0)
            left, right = baseline + h[i][j], baseline - h[i][j]
            energy += left**2 / x + right**2 / (1 - x)
        bounds.append(energy)
    return tuple(bounds)


def accepts(areas, h, budget):
    bounds = energy_bounds(areas, h)
    return rank(h) <= budget and max(bounds) <= LIMIT


def exact_split(x, y):
    return ((x - HALF, 0), (0, y - HALF))


def symmetric_witness(x, budget):
    if budget == 0:
        return ZERO
    if budget == 1:
        t = (x - HALF) / 2
        return ((t, t), (t, t))
    return exact_split(x, x)


def main():
    preferred = Q(4, 5)
    assert energy_bounds((Q(11, 20), HALF), ZERO)[0] == Q(100, 99)
    for expected, areas in enumerate(((HALF, HALF), (preferred, HALF),
                                      (preferred, preferred))):
        h = exact_split(*areas)
        assert rank(h) == expected
        assert energy_bounds(areas, h) == (1, 1)
        assert accepts(areas, h, expected)
        assert accepts(areas, ZERO, 0) == (expected == 0)
        print(f"Areas {str(areas[0])}, {str(areas[1])}: exact split rank {rank(h)}")

    # Grid search only demonstrates the constructive upper bounds.
    # The null-vector argument in the note proves optimality off the grid.
    for budget, expected in enumerate((5497, 5700, 8000)):
        for n in range(8000, 4999, -1):
            x = Q(n, 10000)
            h = symmetric_witness(x, budget)
            if accepts((x, x), h, budget):
                break
        else:
            raise RuntimeError("No witness on grid")
        assert n == expected
        print(f"Rank budget {budget}: x={x}, redesign={preferred - x}")


if __name__ == "__main__":
    main()
