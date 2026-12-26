"""Certified comparisons for paths and signed sums of square roots."""
from fractions import Fraction
from math import isqrt
from typing import NamedTuple

from .distance import _path, _precision, _rational


class Comparison(NamedTuple):
    """Closed bounds on a signed difference. Strict decisions exclude zero."""
    lower: Fraction
    upper: Fraction
    bits: int
    decision: str
    method: str
    rank: int | None


def _sqrt_if_rational(q):
    n, d = q.as_integer_ratio()
    a, b = isqrt(n), isqrt(d)
    if a*a == n and b*b == d:
        return Fraction(a, b)
    return None


def _collect(terms, constant):
    """Fold identical radicands and rational roots in one pass."""
    values = {Fraction(1): _rational(constant)}
    for c, q in terms:
        c, q = _rational(c), _rational(q)
        if q < 0:
            raise ValueError("negative radicand")
        if q and c:
            values[q] = values.get(q, 0) + c
    reduced = {}
    for q, c in values.items():
        if not c:
            continue
        root = _sqrt_if_rational(q)
        if root is None:
            reduced[q] = c
        else:
            reduced[Fraction(1)] = reduced.get(1, 0) + c*root
    return tuple((c, q) for q, c in reduced.items() if c)


def _merge(collected):
    # Representatives are input-dependent. Keep a zero group until the end
    # so the representative does not change if that class occurs again.
    groups = {}
    for c, q in sorted(collected, key=lambda term: term[1]):
        for r in groups:
            ratio = _sqrt_if_rational(q/r)
            if ratio is not None:
                groups[r] += c*ratio
                break
        else:
            groups[q] = c
    return tuple((c, q) for q, c in groups.items() if c)


def normalize(terms, *, constant=0):
    """Return signed (coefficient, radicand) pairs, one per rational square class.

    An empty tuple proves exact zero. To compare two expressions, normalize
    their difference together. Representatives need not agree across calls.
    """
    return _merge(_collect(terms, constant))


def multiply(left, right):
    """Distribute a product of two real root sums and merge equivalent roots."""
    a = normalize(left)
    b = a if left is right else normalize(right)
    return normalize((c*d, q*r) for c, q in a for d, r in b)


def _basis(terms, cap):
    # products[mask] = product of the generators selected by that mask.
    if (len(terms)-1).bit_length() > cap:
        return None
    products = [Fraction(1)]
    coefficients = [Fraction(0)]
    for c, q in terms:
        for mask, r in enumerate(products):
            factor = _sqrt_if_rational(q/r)
            if factor is not None:
                coefficients[mask] += c*factor
                break
        else:
            width = len(products)
            if width.bit_length()-1 >= cap:
                return None
            products += [p*q for p in products]
            coefficients += [Fraction(0)]*width
            coefficients[width] = c
    return coefficients, products


def _signed_margin(poly, products):
    """Return sign and a rational lower bound on magnitude, positive off zero."""
    if len(poly) == 1:
        x = poly[0]
        return (x > 0) - (x < 0), abs(x)

    size = len(poly)//2
    a, b, d = poly[:size], poly[size:], products[size]
    sa, ma = _signed_margin(a, products)
    sb, mb = _signed_margin(b, products)
    if not sb:
        return sa, ma
    if not sa or sa == sb:
        # d / (1 + floor(sqrt(d))) <= sqrt(d).
        return sb, ma + mb*d/(1 + isqrt(d.numerator//d.denominator))

    # Opposite signs. (sqrt(P_i) sqrt(P_j)) = P_{i&j} sqrt(P_{i^j}).
    delta = [Fraction(0)]*size
    for i in range(size):
        for j in range(i+1):
            value = (a[i]*a[j] - d*b[i]*b[j])*products[i & j]
            delta[i ^ j] += value if i == j else 2*value
    sd, md = _signed_margin(delta, products)
    # |A + B sqrt(d)| = |delta| / (|A| + |B| sqrt(d)).
    denominator_bound = sum(
        abs(c)*(1 + isqrt(q.numerator//q.denominator))
        for c, q in zip(poly, products) if c
    )
    return sa*sd, md/denominator_bound


def _separate(constant, roots, bits):
    """Enclose signed irrational roots with absolute, not relative, precision."""
    scale = 1 << bits
    units = 0
    for sign, q in roots:
        k = isqrt((q.numerator << (2*bits)) // q.denominator)
        units += k if sign > 0 else -k-1
    lo = constant + Fraction(units, scale)
    hi = constant + Fraction(units + len(roots), scale)
    if lo == 0 or hi == 0:
        # The last root is irrational and lies strictly between a and b.
        # Bound its gap to the touching endpoint by a difference of squares.
        a, b = Fraction(k, scale), Fraction(k+1, scale)
        left, right = (q-a*a)/(2*b), (b*b-q)/(2*b)
        if sign < 0:
            left, right = right, left
        lo, hi = lo + left, hi - right
    return lo, hi


def _report(lo, hi, bits, method, rank=None):
    if lo > hi:
        raise ArithmeticError("inconsistent bounds")
    if lo > 0:
        decision = "above"
    elif hi < 0:
        decision = "below"
    elif lo == hi:
        decision = "equal"
    else:
        decision = "unresolved"
    return Comparison(lo, hi, bits, decision, method, rank)


def _parts(terms):
    constant = Fraction(0)
    roots = []
    for c, q in terms:
        if q == 1:
            constant += c
        else:
            # Absorb the weight so a huge coefficient does not magnify width.
            roots.append((1 if c > 0 else -1, q*c*c))
    return constant, roots


def compare_roots(terms, *, constant=0, start=8, limit=256, rank_limit=4):
    """Compare constant + sum(c*sqrt(q) for c,q in terms) against zero.

    int and Fraction only. 'limit' caps dyadic refinement, 'rank_limit'
    independently caps exact sign recursion. Set rank_limit=0 to disable
    recursion. Exact cancellation by rational ratios stays enabled.
    """
    _precision(start)
    _precision(limit)
    if limit < start:
        raise ValueError("limit must be at least start")
    if type(rank_limit) is not int or rank_limit < 0:
        raise ValueError("rank_limit must be a nonnegative integer")

    raw = _collect(terms, constant)
    offset, roots = _parts(raw)
    if not roots:
        return _report(offset, offset, 0, "rational")
    lo, hi = _separate(offset, roots, start)
    if lo > 0 or hi < 0:
        return _report(lo, hi, start, "interval")

    reduced = _merge(raw)
    offset, roots = _parts(reduced)
    if not roots:
        return _report(offset, offset, start, "reduced")

    bits = start
    if len(reduced) < len(raw):
        lo, hi = _separate(offset, roots, bits)
    while True:
        if lo > 0 or hi < 0:
            return _report(lo, hi, bits, "interval")
        if bits == limit:
            break
        bits = min(2*bits, limit)
        lo, hi = _separate(offset, roots, bits)

    basis = _basis(reduced, rank_limit)
    if basis is None:
        return _report(lo, hi, bits, "unresolved")
    poly, products = basis
    sign, margin = _signed_margin(poly, products)
    if not sign or margin <= 0:
        raise ArithmeticError("nonempty reduced sum produced zero margin")
    if sign > 0:
        lo = max(lo, margin)
    else:
        hi = min(hi, -margin)
    return _report(lo, hi, bits, "symbolic", len(products).bit_length()-1)


def compare_paths(left, right, *, threshold=0, start=8, limit=256, rank_limit=4):
    """Bound length(left) - length(right) - threshold and compare it to zero.

    Supply displacements, one common positive dimension across both paths.
    Empty paths have length zero. Each iterable is consumed once.
    """
    a, dim = _path(left)
    b = a if left is right else _path(right, dim)[0]
    terms = ((c, q) for c, row in ((1, a), (-1, b)) for q in row)
    return compare_roots(terms, constant=-_rational(threshold), start=start,
                         limit=limit, rank_limit=rank_limit)
