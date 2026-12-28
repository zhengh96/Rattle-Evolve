"""Exact scalar and quadratic checks for BOUND.md. Run with python3."""

from fractions import Fraction as Q
from math import comb


def coefficients(f):
    """Coefficients of 1, P, N, P^2, PN, N^2 for a known quadratic."""
    c = f(0, 0)
    p = (f(1, 0) - f(-1, 0)) / 2
    n = (f(0, 1) - f(0, -1)) / 2
    pp = f(1, 0) - c - p
    nn = f(0, 1) - c - n
    pn = f(1, 1) - c - p - n - pp - nn
    return c, p, n, pp, pn, nn


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the checks.")
    a = Q(2, 3) * (1 - Q(6, 32))
    A = a / 4
    b = 6 * A - Q(8, 12)
    r = b - Q(1, 36)
    assert (a, A, b, r) == (Q(13, 24), Q(13, 96), Q(7, 48), Q(17, 144))
    switch = a + Q(1, 3)
    assert switch == Q(7, 8)
    for c in (Q(4, 3), Q(7)):
        assert c * (switch**2 - Q(1, 3)) >= a
    assert Q(3, 4) > switch / 2 > Q(1, 7)
    assert a - Q(1, 7) + Q(2, 3) - Q(7, 3) < 0
    assert a - Q(1, 7) + Q(1, 3) - A - Q(7, 12) > 0
    assert A * Q(3, 4) == Q(13, 128)
    assert Q(4, 3) ** 2 * Q(13, 128) == Q(13, 72)
    factor = Q(6 * 18, 24 * 23)
    assert factor == Q(9, 46)
    upper = Q(1, 2)
    assert (upper - r) / 7 < Q(1, 12)

    def gap(P, N, case):
        h = b + Q(3, 4) * P + Q(2, 3) * N
        squares = Q(1, 12) * P
        if case == 3:
            squares = Q(1, 144) + (P - Q(1, 12)) * (P - r) / 7
        correction = (7 * P - Q(4, 3) * N) ** 2 / 24
        return Q(51, 41) * h**2 - factor * (49 * squares + Q(13, 72) * N - correction)

    for case in (1, 2, 3):
        c, p, n, pp, pn, nn = coefficients(lambda P, N: gap(P, N, case))
        assert n > 0 and pn >= 0 and nn >= 0
        if case == 1:
            assert pp > 0 and (p + pn / 12) ** 2 < 4 * pp * gap(0, Q(1, 12), case)
        elif case == 2:
            assert pp > 0 and p + 2 * upper * pp > 0 and gap(upper, 0, case) > 0
        else:
            assert pp < 0 and min(gap(r, 0, case), gap(upper, 0, case)) > 0
    hit = 1 - Q(18 * 17, 24 * 23)
    assert hit == Q(41, 92) == 1/(1+Q(51, 41))
    ceiling = Q(1, 20) / hit * Q(comb(32, 6), comb(24, 6))
    assert ceiling == Q(32364, 42845) < Q(4, 5)
    print(f"Scalar and quadratic checks passed. Ceiling = {ceiling} = {float(ceiling):.10f}")


if __name__ == "__main__":
    main()
