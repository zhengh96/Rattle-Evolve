"""Certify when a sampling endpoint is robust to missing interaction information."""
from fractions import Fraction

from ._exact import _fraction


def _exact(value):
    if type(value) is not int and not isinstance(value, Fraction):
        raise TypeError("supply integers or exact fractions")
    return _fraction(value)


def _check(a, b, c):
    if min(a, b) < 0 or c*c > a*b:
        raise ValueError("inconsistent variances and covariance")


def certify(n: int, price: Fraction, a: Fraction, b: Fraction, c: Fraction, *,
            first: tuple[Fraction, Fraction, Fraction] | None = None) -> int | None:
    """Return n or 0 shared draws if certified optimal, else None.

    Two deterministic symmetric statistics each take n iid draws from one law.
    Minimize (1 + price * (1 - k/n)) times the variance of their sum.
    Supply both variances and the covariance at k=n. Optional first contains
    the same three moments for the summed first-order projections.
    """
    if type(n) is not int:
        raise TypeError("n must be a plain integer")
    r, a, b, c = map(_exact, (price, a, b, c))
    if n < 2 or r < 0:
        raise ValueError("need at least two draws and a nonnegative price")
    _check(a, b, c)
    total = a+b
    full, separate = total+2*c, (1+r)*total
    # A lower bound on cost times variance attains its minimum over k<n
    # at 0 or n-1. Only n-1 remains to check against the cheaper endpoint.
    t = Fraction(n-1, n)
    if first is None:
        h, q, residual = Fraction(0), t, a*b
    else:
        x, y, h = map(_exact, first)
        _check(x, y, h)
        _check(a-x, b-y, c-h)
        q = Fraction(n-2, n)
        residual = (a-x)*(b-y)
    # Compare m * (total + 2*t*h + q*(c-h) - q*sqrt(residual))
    # without approximating the square root or losing the sign.
    m = 1+r/n
    lhs = m*(total + 2*t*h + q*(c-h)) - min(full, separate)
    if lhs < 0 or lhs*lhs < (m*q)**2 * residual:
        return None
    return n if full <= separate else 0
