"""Audit finite Bennett roots and screen path overlap with exact rational arithmetic."""
from collections import Counter
from collections.abc import Mapping, Set
from fractions import Fraction as Q
from typing import NamedTuple

from .distance import _precision, _rational


class Residual(NamedTuple):
    """Bounds on exp(scale) times the forward minus reverse occupancy sum."""
    lower: Q
    upper: Q
    scale: Q


class PilotOverlap(NamedTuple):
    """A common raw-work cut, counts on the wrong sides and a mass upper limit."""
    cut: Q
    forward_tail: int
    reverse_tail: int
    upper: Q


def _tail_upper(n, j, risk):
    # Spend risk / (2 (j+1)(j+2)) on this direction and count. Round down
    # to 2^-m. Apply E[r^X] to X~Binomial(n,u) at r=2^-t with ln 2 < 7/10.
    budget = risk / (2*(j+1)*(j+2))
    m = ((budget.denominator-1)//budget.numerator).bit_length()
    if not j:
        return min(Q(1), Q(7*m, 10*n))
    t = 1
    while j*((1 << (t+1))-2) < m+t*j:
        t += 1
    return min(Q(1), Q(7*(m+t*j)*(1 << t), 10*n*((1 << t)-1)))


def pilot_overlap(forward, reverse, *, labels, paired, risk):
    """Upper confidence limit on the common mass of forward and reverse path laws.

    Use fixed counts of iid starts per direction and raw work in process
    signs. Supply one forward work from a uniform label per start, or with
    paired=True a sequence of all label works per start. Reverse is fixed.
    Only the forward label choice may change. See research/bar.md.
    """
    if type(labels) is not int or labels < 1 or type(paired) is not bool:
        raise ValueError("positive integer label count and Boolean paired flag required")
    risk = _rational(risk)
    if not 0 < risk < 1:
        raise ValueError("require 0 < risk < 1")
    unordered = (Mapping, Set, bytes, bytearray, memoryview)
    if isinstance(forward, unordered) or isinstance(reverse, unordered):
        raise TypeError("supply individual observations with repeats")
    if paired:

        def minimum(row):
            if isinstance(row, unordered):
                raise TypeError("supply all label works including repeats")
            values = tuple(map(_rational, row))
            if len(values) != labels:
                raise ValueError("wrong number of labels at a start")
            return min(values)

        forward = map(minimum, forward)
    f, r = Counter(map(_rational, forward)), Counter(map(_rational, reverse))
    if not f or not r:
        raise ValueError("both work samples must be nonempty")
    nf, nr = f.total(), r.total()
    factor = 1 if paired else labels
    # Minimize observed weighted contamination. Confidence holds for every
    # cut at once. Ties belong entirely to the reverse tail at the cut.
    left, right = 0, nr
    best = None
    for cut in sorted(f.keys() | {-x for x in r}):
        cost = factor*nr*left + nf*right
        if best is None or cost < best[0]:
            best = (cost, cut, left, right)
        left += f[cut]
        right -= r[-cut]
    _, cut, left, right = best
    upper = factor*_tail_upper(nf, left, risk) + _tail_upper(nr, right, risk)
    return PilotOverlap(cut, left, right, min(Q(1), upper))


def _exp_minus(x, bits):
    """Bracket exp(-x) for rational x >= 0. All rounding is outward."""
    if x == 0:
        return Q(1), Q(1)
    if x >= bits:  # exp(1) > 2
        return Q(0), Q(1, 1 << bits)
    shifts = 0
    while x > 1:
        x /= 2
        shifts += 1
    unit = 1 << (bits + shifts + 4)
    # Lower and upper Taylor sums at consecutive odd/even degrees.
    term = total = Q(1)
    n = 0
    while True:
        n += 1
        term *= x/n
        total -= term
        if term*unit <= 1:
            break
        n += 1
        term *= x/n
        total += term
    low = (unit*total)//1
    high = -((-unit*(total+term))//1)
    for _ in range(shifts):
        low = (low*low)//unit
        high = -((-high*high)//unit)
    return Q(low, unit), Q(high, unit)


def _samples(forward, reverse, bits):
    _precision(bits)
    if any(isinstance(sample, (Mapping, Set)) for sample in (forward, reverse)):
        raise TypeError("pass individual samples with repeats, e.g. Counter.elements()")
    return Counter(map(_rational, forward)), Counter(map(_rational, reverse))


def _inputs(forward, reverse, bits):
    f, r = _samples(forward, reverse, bits)
    if not f or not r:
        raise ValueError("both work samples must be nonempty")
    return f, r, Q(f.total(), r.total())


def _tails(counts):
    # For t = exp(-x), use t/(k+t) = t/k - t**2/(k*(k+t)).
    # Remove a whole leading order only when its exact coefficient vanishes.
    first = Counter()
    for (x, k), c in counts.items():
        first[x] += c/k
    for (x, k), c in counts.items():
        if c:
            if first[x]:
                yield x, x, k, c
            else:
                yield 2*x, x, k, -c/k


def _evaluate(f, r, ratio, delta, bits):
    # Turn near-one terms into exact counts minus small positive tails.
    counts = Counter()
    constant = Q(0)
    for group, sign, k in ((f, 1, ratio), (r, -1, 1/ratio)):
        for w, count in group.items():
            x = w-sign*delta
            if x == 0:
                constant += sign*count/(1+k)
            elif x > 0:
                counts[x, k] += sign*count
            else:
                constant += sign*count
                counts[-x, 1/k] -= sign*count
    tails = list(_tails(counts))
    scale = Q(0) if constant else min((p for p, _, _, _ in tails), default=Q(0))
    low = high = constant
    unit = 1 << bits
    for power, x, k, c in tails:
        a, b = _exp_minus(x, bits)
        left, right = (a, b) if power-scale == x else _exp_minus(power-scale, bits)
        # Bound the numerator and denominator independently. Round each
        # contribution to a common dyadic grid to bound denominator growth.
        l = left/(k+b)
        h = right/(k+a)
        if c < 0:
            l, h = h, l
        low += Q((unit*c*l)//1, unit)
        high -= Q((-unit*c*h)//1, unit)
    return Residual(low, high, scale)


def residual(forward, reverse, delta, *, bits=96):
    """Return a signed enclosure at delta, with a positive scaling factor."""
    return _evaluate(*_inputs(forward, reverse, bits), _rational(delta), bits)


def prefix_residual(forward, reverse, delta, *, final, bits=96):
    """Enclose the unscaled residual over all finite missing works.

    final=(n_forward, n_reverse) fixes both completed counts. Observed
    works are immutable, equally weighted and in reduced process signs.
    Each direction may still be empty. Only strict signs certify a side.
    """
    if type(final) is not tuple or len(final) != 2 or any(
        type(n) is not int or n < 1 for n in final
    ):
        raise ValueError("final must be a pair of positive integer counts")
    nf, nr = final
    if any(isinstance(s, (str, bytes, bytearray, memoryview)) for s in (forward, reverse)):
        raise TypeError("pass individual works, not text or binary buffers")
    f, r = _samples(forward, reverse, bits)
    missing_f, missing_r = nf - f.total(), nr - r.total()
    if min(missing_f, missing_r) < 0:
        raise ValueError("observed count exceeds final count")
    low, high, scale = _evaluate(f, r, Q(nf, nr), _rational(delta), bits)
    # A future term has magnitude at most one in unscaled units.
    a, b = _exp_minus(scale, bits)
    return Residual(min(low*a, low*b) - missing_r,
                    max(high*a, high*b) + missing_f, Q(0))


def _returns(rows, total):
    if isinstance(rows, (Mapping, Set)):
        raise TypeError("pass one (work, status) pair per attempt, including repeats")
    if type(total) is not int or total <= 0:
        raise ValueError("need a positive integer hit count in each direction")
    hits, unknown = [], []
    attempts = 0
    for row in rows:
        if isinstance(row, (Mapping, Set)):
            raise TypeError("an attempt must be an ordered (work, status) pair")
        work, status = row
        attempts += 1
        w = _rational(work)
        if status is None:
            unknown.append(w)
        elif status is True:
            hits.append(w)
        elif status is not False:
            raise TypeError("each status must be True, False or None")
    k = total - len(hits)
    if not 0 <= k <= len(unknown):
        raise ValueError("hit count incompatible with retained flags")
    unknown.sort()
    return attempts, Counter(hits + unknown[:k]), Counter(hits + unknown[len(unknown)-k:])


def return_residuals(forward, reverse, delta, *, forward_hits, reverse_hits, bits=96):
    """Enclose the minimum and maximum restricted BAR scores at delta.

    Each attempted path supplies (reduced work, end-in-target flag or None).
    Use reverse-process signs. The exact hit totals include known hits.
    Each returned Residual has its own positive scaling factor. Compare signs.
    """
    _precision(bits)
    d = _rational(delta)
    nf, f_small, f_large = _returns(forward, forward_hits)
    nr, r_small, r_large = _returns(reverse, reverse_hits)
    ratio = Q(nf, nr)  # attempts, including paths that missed
    # A forward contribution falls with work. A signed reverse one rises.
    low = _evaluate(f_large, r_small, ratio, d, bits)
    if f_large == f_small and r_small == r_large:
        return low, low
    return low, _evaluate(f_small, r_large, ratio, d, bits)


def _width(value):
    w = _rational(value)
    if w <= 0:
        raise ValueError("width must be positive")
    return w


def bracket(forward, reverse, *, width=Q(1, 2**40), bits=96, steps=128):
    """Return rational endpoints or None if the requested width is unproved."""
    f, r, ratio = _inputs(forward, reverse, bits)
    width = _width(width)
    _precision(steps)
    lo, hi = min(min(f), -max(r)), max(max(f), -min(r))
    for _ in range(steps):
        if hi-lo <= width:
            break
        mid = (lo+hi)/2
        value = _evaluate(f, r, ratio, mid, bits)
        if value.upper <= 0:
            lo = mid
        if value.lower >= 0:
            hi = mid
        if value.lower < 0 < value.upper:
            # An exact root at the midpoint need not simplify symbolically.
            a, b = (lo+mid)/2, (hi+mid)/2
            if _evaluate(f, r, ratio, a, bits).upper <= 0:
                lo = a
            if _evaluate(f, r, ratio, b, bits).lower >= 0:
                hi = b
            if lo != a and hi != b:
                return None
    if hi-lo > width:
        return None
    return lo, hi


def verify(forward, reverse, endpoints, *, width=Q(1, 2**40), bits=96):
    """Recheck an interval without trusting its producer or replaying search."""
    f, r, ratio = _inputs(forward, reverse, bits)
    lo, hi = map(_rational, endpoints)
    width = _width(width)
    if not 0 <= hi-lo <= width:
        return False
    return ((lo <= min(min(f), -max(r)) or _evaluate(f, r, ratio, lo, bits).upper <= 0)
            and (hi >= max(max(f), -min(r)) or _evaluate(f, r, ratio, hi, bits).lower >= 0))
