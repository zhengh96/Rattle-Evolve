"""Certify a minimum of balanced logistic variances over an independent cost box."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from collections.abc import Sequence

from ._exact import _fraction

Number = int | Fraction


@dataclass(frozen=True)
class Bounds:
    lower: Fraction
    upper: Fraction
    complete: bool
    corners: int


def _rational(x):
    if type(x) not in (int, Fraction):
        raise ValueError("use int or Fraction for exact inputs")
    return _fraction(x)


def _probabilities(costs, k, unit):
    """Return intervals for unit*x/(x+c), with x chosen to balance the sum."""
    n = len(costs)
    ordered = sorted(costs)
    # The kth and (k+1)st costs also bound x, even in the presence of
    # extreme outliers. See the two one-sided counts in the derivation.
    x_min = ordered[0]*k/(n-k)
    x_max = ordered[-1]*k/(n-k)
    if type(k) is int:
        x_min = max(x_min, ordered[k-1]/n)
        x_max = min(x_max, ordered[k]*n)
    # Work on an integer grid for x with a common denominator, doubling
    # the denominator at each step instead of rounding the bisection.
    left = x_min.numerator * x_max.denominator
    right = x_max.numerator * x_min.denominator
    den = x_min.denominator * x_max.denominator
    nums = [(c.numerator, c.denominator) for c in costs]
    iterations = (right//left).bit_length() + unit.bit_length() + 3
    for _ in range(iterations):
        mid = left + right
        den *= 2
        p = [unit * mid*b // (mid*b + a*den) for a,b in nums]
        diff = k*unit - sum(p)
        if 0 <= diff <= n:
            # All probabilities move in the same direction toward the root.
            # The sum can move by at most n grid units, hence so can each term.
            return [(max(0, v-n), min(unit, v+n+1)) for v in p]
        if diff < 0:
            left, right = 2*left, mid
        else:
            left, right = mid, 2*right
    # The current grid interval has relative width < 1/unit. The derivative
    # of p with respect to log x is at most 1/4.
    return [(max(0, v-1), min(unit, v+2)) for v in p]


def _enclose(box, k, unit):
    low, high = zip(*box)
    if low == high:
        return _probabilities(low, k, unit)
    # All coordinates constrain the same x. Use each informative one to
    # bound x before evaluating a tail with a wide cost ratio.
    small = _probabilities(low, k, unit)
    large = _probabilities(high, k, unit)
    xmin = max(c*p/(unit-p) for c,(p,_) in zip(low,small,strict=True))
    xmax = min((c*q/(unit-q) for c,(_,q) in zip(high,large,strict=True)
                if q < unit), default=max(high)*k/(len(box)-k))
    out = []
    for lo, hi in box:
        out.append((unit*xmin // (xmin+hi), -((-unit*xmax) // (xmax+lo))))
    return out


def _reduce(box, k, bias, unit):
    while True:
        ps = _enclose(box, k, unit)
        if all(x == y for x,y in box):
            return ps
        d0 = d1 = h0 = h1 = 0
        slopes = []
        for (p,q), (a,b) in zip(ps, bias, strict=True):
            l, r = 4*unit-8*q+a, 4*unit-8*p+b
            slopes.append((l, r))
            u, v = p*(unit-p), q*(unit-q)
            z0 = min(u, v)
            z1 = unit*unit//4 if p <= unit//2 <= q else max(u, v)
            d0 += z0
            d1 += z1
            h0 += min(l*z0, l*z1)
            h1 += max(r*z0, r*z1)
        if not d0:
            return ps
        changed = False
        for i, ((x,y), (l,r)) in enumerate(zip(box, slopes, strict=True)):
            if x == y:
                continue
            # dF/d log c_i = z_i * (weighted mean slope - local slope).
            if min(l*d0, l*d1) > h1:
                box[i] = (y, y)
            elif max(r*d0, r*d1) < h0:
                box[i] = (x, x)
            else:
                continue
            changed = True
        if not changed:
            return ps


def _range(ps, bias, unit):
    low = high = 0
    for (p,q), (a,b) in zip(ps, bias, strict=True):
        v = 4*p*(unit-p)
        w = 4*q*(unit-q)
        low += min(v+a*p, w+a*q)
        high += (unit*unit if p <= unit//2 <= q else max(v,w)) + max(b*p,b*q)
    return low, high


def minimize(costs: Sequence[tuple[Number, Number]], mass: int,
             linear: Sequence[Number] | None = None, *,
             bits: int = 80, max_corners: int = 4096) -> Bounds:
    """Bound min sum(4 p_i (1-p_i) + linear_i p_i), p_i=x/(x+c_i).

    The common x>0 makes sum(p_i)=mass. Each positive rational c_i varies
    independently over its own closed interval. A complete result covers
    all remaining corners after monotone elimination, up to numerical bounds.
    An incomplete result uses a box lower bound and a feasible upper bound.
    """
    if type(mass) is not int:
        raise ValueError("expected integer mass")
    return _solve(costs, mass, linear, bits, max_corners)


def minimize_fractional(costs: Sequence[tuple[Number, Number]], mass: Number,
                        *, bits: int = 80, max_corners: int = 4096) -> Bounds:
    """Bound four times the minimum variance sum without a linear term.

    For a nonintegral total, refuse unless the other costs on each free
    coordinate satisfy the ratio condition. Integral totals use minimize.
    """
    k = _rational(mass)
    if k.denominator == 1:
        return minimize(costs, k.numerator, bits=bits, max_corners=max_corners)
    return _solve(costs, k, None, bits, max_corners)


def _require_curvature(box):
    if len(box) <= 2:
        return
    # Each extremum can lose two indices, the moving coordinate and
    # the opposite extremum. A cost cannot take two values at once.
    smallest = sorted((lo, i) for i, (lo, _) in enumerate(box))[:3]
    largest = sorted(((hi, i) for i, (_, hi) in enumerate(box)), reverse=True)[:3]
    for i, (lo, hi) in enumerate(box):
        if lo == hi:
            continue
        for a, j in smallest:
            for b, h in largest:
                if i != j and i != h and j != h and b > a and b*b + a*a > 62*a*b:
                    raise ValueError("cannot certify fractional mass at this cost ratio")


def _solve(costs, mass, linear, bits, max_corners):
    if (type(bits) is not int or bits < 2 or type(max_corners) is not int
            or max_corners < 1):
        raise ValueError("bits must be >= 2 and max_corners >= 1")
    if not isinstance(costs, Sequence) or any(
            not isinstance(pair, Sequence) or len(pair) != 2 for pair in costs):
        raise ValueError("expected a sequence of ordered cost pairs")
    if linear is not None and not isinstance(linear, Sequence):
        raise ValueError("expected an ordered sequence of coefficients")
    box = [(_rational(a), _rational(b)) for a,b in costs]
    coeff = [Fraction(0)]*len(box) if linear is None else [_rational(a) for a in linear]
    if len(box) < 2 or not 0 < mass < len(box):
        raise ValueError("need at least two costs and mass strictly between zero and n")
    if any(not 0 < a <= b for a,b in box):
        raise ValueError("positive ordered costs required")
    if len(coeff) != len(box) or max(coeff)-min(coeff) > 2:
        raise ValueError("one coefficient per cost, with spread <= 2")
    if type(mass) is not int:
        if linear is not None:
            raise ValueError("fractional mass does not support a linear term")
        _require_curvature(box)
    unit = 1 << bits
    offset = (max(coeff)+min(coeff))/2
    bias = [((a-offset)*unit//1, -((offset-a)*unit//1)) for a in coeff]
    cover = _reduce(box, mass, bias, unit)
    free = [i for i,(a,b) in enumerate(box) if a != b]
    free.sort(key=box.__getitem__)
    ordered = (len({coeff[i] for i in free}) <= 1 and
               all(box[i][1] <= box[j][0] for i,j in zip(free, free[1:])))
    required = len(free)+1 if ordered else 2**len(free)
    complete = required <= max_corners
    costs_at_corner = [a for a,b in box]
    lower = upper = None
    count = 0
    if not complete:
        choices = [(0,)*len(free)]
    elif ordered:
        choices = ((0,)*j + (1,)*(len(free)-j) for j in range(len(free)+1))
    else:
        choices = product((0,1), repeat=len(free))
    for choice in choices:
        for i, side in zip(free, choice, strict=True):
            costs_at_corner[i] = box[i][side]
        ps = _probabilities(costs_at_corner, mass, unit) if free else cover
        l, h = _range(ps, bias, unit)
        lower = l if lower is None else min(lower, l)
        upper = h if upper is None else min(upper, h)
        count += 1
    if not complete:
        lower, _ = _range(cover, bias, unit)
    shift = mass*offset
    return Bounds(shift+Fraction(lower, unit**2), shift+Fraction(upper, unit**2),
                  complete, count)
