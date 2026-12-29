"""Lower bounds on event changes for fair labels or a fixed unknown label bias.

Read research/label_path.md before interpreting a bound. Each routine returns
a necessary bound. The count routines distinguish total changes, normalized
motion and a variance ratio. Passing a lower bound cannot establish feasibility.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, comb, isqrt


def _probability(value, high=1):
    if type(value) is int:
        value = Q(value)
    if (type(value) is not Q or type(value.numerator) is not int
            or type(value.denominator) is not int or not 0 <= value <= high):
        raise ValueError("expected a probability in range as a built-in int or exact Fraction")
    return value


def stationary(d, *, epsilon=0):
    """Stationary path of arbitrary length with label-history error at most epsilon.

    At epsilon=0 this is sharp given only a lower bound d on E[X_t L_t].
    Do not use this limit if only a finite window has the stated guarantee.
    """
    d = _probability(d)
    e = _probability(epsilon, Q(1, 2))
    gap = d - 2*e
    if gap <= 0:
        return Q(0)
    k = max(1, ceil(2/gap) - 2)
    return max(d - Q(1, 2) - e, (gap - Q(1, k+1))/k)


@lru_cache(maxsize=128)
def _score(n, k):
    """Expected best offline agreement minus k per change over n fair signs."""
    # Keys are clipped differences between the two optimal ending scores.
    # Counts and the sum of twice the running midpoint are integers.
    counts = {0: 1}
    twice = 0
    for _ in range(n):
        nxt = {}
        twice *= 2
        for z, count in counts.items():
            for w in (z-2, z+2):
                key = max(-k, min(w, k))
                twice += count * (abs(w) - abs(key))
                nxt[key] = nxt.get(key, 0) + count
        counts = nxt
    twice += sum(abs(z)*count for z, count in counts.items())
    return Q(twice, 2**(n+1))


def finite(d, n, *, epsilon=0):
    """Lower bound on the expected fraction of changes over n-1 transitions.

    Require E[X_t L_t] >= d at every time. The probability of label +1
    given every observed label history must be within epsilon of 1/2.
    No hidden-state Markov assumption. Use modest n (hundreds to thousands).
    """
    d = _probability(d)
    e = _probability(epsilon, Q(1, 2))
    if type(n) is not int or n < 2:
        raise ValueError("n must be a built-in integer of at least two")
    gap = d - 2*e
    pair = max(Q(0), d - Q(1, 2) - e)
    # A constant sign chosen after seeing the string scores E|sum L_i|.
    if gap <= 0 or gap <= Q(comb(n-1, (n-1)//2), 2**(n-1)):
        return pair

    def bound(k):
        return (n*gap - _score(n, k))/(k*(n-1))

    # n*gap - score is concave in k. Once its ratio to k stops
    # increasing, no later ratio is higher. k >= n forces a constant optimum.
    # Bracket the first nonpositive difference before binary search.
    lo = hi = 1
    while hi < n and bound(hi+1) > bound(hi):
        lo, hi = hi+1, min(n, 2*hi)
    while lo < hi:
        mid = (lo+hi)//2
        if bound(mid+1) > bound(mid):
            lo = mid+1
        else:
            hi = mid
    return max(pair, bound(lo))


def uncertain_bias(delta, n, *, minimum):
    """Finite bound when the fixed iid label probability is in [minimum, 1-minimum].

    Delta bounds the conditional event probability difference from below
    at every time, with the same orientation. This is not a product moment
    for imbalanced labels. Assumes both signs have positive probability.
    """
    delta = _probability(delta)
    a = _probability(minimum, Q(1, 2))
    if type(n) is not int or n < 2:
        raise ValueError("n must be a built-in integer of at least two")
    pair = max(Q(0), 2*(1-a)*(a+delta-1))
    mass = 2*n*a
    net = mass*delta - Q(1, 4)
    if net <= 0:
        return pair
    # After thinning to fair labels, an analytic upper bound on the score
    # gives a lower bound whose forward difference has sign 2*mass/(k+2)-net.
    k = min(n, max(1, ceil(2*mass/net)-2))
    return max(pair, (net - mass/(k+1) - Q(k, 4))/(k*(n-1)))


def reversible(d, *, lag_two_upper=0):
    """Stationary reversible Markov kernel, fair labels, zero lag-one moment.

    lag_two_upper bounds E[L_t L_(t+2)] from above. The default requires
    zero lag-two moment. Round the square root up to protect the lower bound.
    """
    d = _probability(d)
    r = _probability(lag_two_upper)
    a = (1-d*d)*r
    scale = 10**15
    square = a.numerator*a.denominator*scale**2
    s = isqrt(square)
    upper = Q(s + int(s*s != square), a.denominator*scale)
    return max(Q(0), d - Q(1, 2), (d-upper)/2)


def _nonnegative(value):
    if type(value) is int:
        value = Q(value)
    if (type(value) is not Q or type(value.numerator) is not int
            or type(value.denominator) is not int or value < 0):
        raise ValueError("expected a nonnegative built-in int or exact Fraction")
    return value


def _terms(n, blocks, minimum):
    if type(n) is not int or n < 2:
        raise ValueError("n must be a built-in integer of at least two")
    if type(blocks) is not int or not 1 <= blocks <= n:
        raise ValueError("expected 1 to n fixed, nonempty blocks")
    a = _probability(minimum, Q(1, 2))
    # W = sum(n_i - 1/n_i) <= V. The complete bound, including its
    # offset n - blocks - W, is nonincreasing in W. See the proof.
    longest = n - blocks + 1
    correction = Q(blocks**2, n)
    v = n - correction
    u = n * (1 - Q(1, longest**2))
    return 4*a*(1-a)*v*v, v, u, blocks - correction


def _quadratic(n, blocks, minimum, variance_upper):
    weight, v, u, offset = _terms(n, blocks, minimum)
    upper = _nonnegative(variance_upper)
    return (weight/(v+u*upper) if v else Q(0)), offset


def count_changes(delta, n, *, minimum, variance_upper, blocks=1):
    """Lower bound on expected within-block changes of one event, in total.

    Stationary ordinary reversible chains, uncorrelated block counts, common
    label/event law. The fixed label probability lies in [minimum,1-minimum].
    delta bounds the conditional event gap below. variance_upper bounds
    Var(total label count)/(n*p*(1-p)) above. See research/count_motion.md.
    """
    gap = _probability(delta)
    k, offset = _quadratic(n, blocks, minimum, variance_upper)
    return max(Q(0), k*gap*gap-offset)


def motion_ratio(n, *, minimum, variance_upper, blocks=1):
    """Lower bound on expected within-block total variation divided by (n-1)*J.

    Require the count_changes assumptions with a common real score. J > 0 is
    the integral of the excess absolute conditional CDF gap over one half.
    The denominator uses n-1 even when there are several blocks.
    """
    k, offset = _quadratic(n, blocks, minimum, variance_upper)
    if k < 4*offset:
        return Q(0)
    # Round the nonnegative root down. Keep the rational term exact.
    a = k*(k-4*offset)
    scale = 1 << 64
    root = Q(isqrt(a.numerator*a.denominator*scale**2), a.denominator*scale)
    return (k+root)/(n-1)


def variance_floor(ratio_upper, n, *, minimum, blocks=1):
    """Lower bound on Var(total count)/(n*p*(1-p)) under a motion cap.

    Use the assumptions and units of motion_ratio. ratio_upper is a proven
    upper bound on expected within-block total variation divided by (n-1)*J.
    Invert the exact quadratic certificate, before square-root rounding.
    """
    weight, v, u, offset = _terms(n, blocks, minimum)
    ratio = _nonnegative(ratio_upper)
    if not u:
        return Q(0)
    c = ratio*(n-1)
    limit = 4*offset if c <= 4*offset else c*c/(2*(c-2*offset))
    return max(Q(0), (weight/limit-v)/u)
