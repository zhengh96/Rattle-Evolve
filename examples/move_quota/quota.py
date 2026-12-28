"""Bound bidirectional overlap from two event masses and a pooled call quota."""
from fractions import Fraction as F
from operator import index

_TOL = F(1, 10**10)


def _probability(x):
    if type(x) not in (int, F):
        raise TypeError("supply exact integers or fractions")
    x = F(index(x.numerator), index(x.denominator))
    if not 0 <= x <= 1:
        raise ValueError("probability outside [0, 1]")
    return x


def _term(x, y):
    return x * y / (x + y) if x + y else F(0)


def _price(own, other, limit):
    """Squared price interval. An empty local pair has no unique price."""
    if own + other == 0:
        return F(0), limit**2
    price = (other / (own + other))**2
    return price, price


def envelope(p, q, alpha, budget):
    """Return rational lower and upper bounds on the relaxed maximum overlap.

    Local attempts starting inside an event of forward mass p must land inside
    an event of reverse mass q. Global attempts need not. alpha is the forward
    sampling fraction. budget bounds the expected global fraction among all
    attempts, including failures. See README.md for the precise experiment.
    """
    p, q, a, c = map(_probability, (p, q, alpha, budget))
    b = 1 - a
    if not a * b:
        raise ValueError("both directions must have positive sampling fractions")
    deficit = p - q
    if c >= deficit:
        return F(1), F(1)

    # Work with weighted forward and reverse masses, summing to a and b.
    x, y = a * p, b * q
    r, s = a - x, b - y
    if c == 0:
        value = (_term(x, y) + _term(r, s)) / (a * b)
        return value, value

    left, right = max(F(0), c - b * deficit), min(c, a * deficit)
    # At either end an entire local pair may vanish. Check the endpoints
    # before bisecting the continuous interior of the interval.
    ends = [left, right]
    while True:
        u = ends.pop() if ends else (left + right) / 2
        v = c - u
        lower = (_term(x - u, y) + _term(r, s - v) + u * v / c) / (a * b)
        l0, l1 = _price(x - u, y, b)
        r0, r1 = _price(s - v, r, a)
        z = v / c
        below = (1 + l0 - r1) / 2 - z
        above = z - (1 + l1 - r0) / 2
        gap = c * max(below, above, F(0))**2 / (a * b)
        if gap <= _TOL:
            return lower, min(F(1), lower + gap)
        if above > 0:
            left = u
        else:
            right = u
