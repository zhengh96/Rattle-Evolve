"""Single-duration miss observations under stationary reversible sampling.

The nonconstant spectrum must be in [0, cap]. In particular cap must be
justified separately. A fitted lag correlation is not a spectral upper bound.
"""
from fractions import Fraction as Q

from ._exact import _fraction


def _validate(duration, horizon, cap):
    if (type(duration) is type(horizon) is int and 1 <= duration <= horizon
            and type(cap) is Q):
        cap = _fraction(cap)
        if 0 < cap < 1:
            return cap
    raise ValueError("expected integer durations 1 <= duration <= horizon and fractional 0 < cap < 1")


def _below_root(below, steps):
    # Locate a monotone crossing in [0,1]. Exact zeros stay on the right.
    i = 0
    for j in range(1, steps+1):
        i *= 2
        if below(Q(i+1, 1 << j)):
            i += 1
    return Q(i, 1 << steps)


def from_interval(duration: int, horizon: int, cap: Q,
                  lower: Q | int, upper: Q | int) -> tuple[Q, Q]:
    """Propagate a guaranteed interval for misses throughout one fixed duration.

    The two limits are sharp over all compatible chains. Each is rounded
    outward by at most 2**-32. Use the same event and stationary law throughout.
    """
    cap = _validate(duration, horizon, cap)
    if type(lower) not in (Q, int) or type(upper) not in (Q, int):
        raise ValueError("use ordered rational endpoints in [0,1]")
    lower, upper = _fraction(lower), _fraction(upper)
    if not 0 <= lower <= upper <= 1:
        raise ValueError("use ordered rational endpoints in [0,1]")
    if duration == horizon:
        return lower, upper
    if duration == 1:
        return lower**horizon, upper*(cap+(1-cap)*upper)**(horizon-1)

    def sticky(p,n):
        return p*(cap+(1-cap)*p)**(n-1)

    steps = 34+horizon.bit_length()
    lo, hi = lower, upper
    if 0 < lower < 1:
        p = _below_root(lambda x: x**duration < lower, steps)
        lo = p**horizon
    if 0 < upper < 1:
        p = _below_root(lambda x: sticky(x,duration) < upper, steps)
        hi = min(upper, sticky(p+Q(1,1 << steps),horizon))
    return lo,hi


def _lower_success(n,x,tail,steps):
    if x == 0:
        return Q(0)

    # Sum the shorter of the success tail and its complement. Factor
    # out the common power before evaluating the homogeneous polynomial.
    direct = 2*x > n
    start = x if direct else n-x+1
    threshold = tail if direct else 1-tail
    coefficients = []
    choose = 1
    for i in range(1,n-start+1):
        choose = choose*(n+1-i)//i
        coefficients.append(choose)

    def below(p):
        a,d = p.numerator,p.denominator
        u,v = (a,d-a) if direct else (d-a,a)
        poly = power = 1
        for coefficient in coefficients:
            power *= v
            poly = poly*u + coefficient*power
        left = poly*u**start*threshold.denominator
        right = d**n*threshold.numerator
        return left < right if direct else left > right

    return _below_root(below,steps)


def from_independent_runs(duration: int, horizon: int, cap: Q, *, starts: int,
                          misses: int, alpha: Q) -> tuple[Q, Q]:
    """Two-sided confidence interval for a future stationary run's miss probability.

    Use only independent identical equilibrium starts with fixed duration,
    sample size, horizon, event and alpha. Count each run once, only if all
    observations miss. Do not supply overlapping windows or restart branches
    with shared history. Coverage is at least 1-alpha under these assumptions.
    The limits include at most 2**-32 outward numerical slack relative to
    the propagated equal-tail Clopper-Pearson limits.
    """
    cap = _validate(duration, horizon, cap)
    message = "expected 0 <= misses <= starts, positive starts and fractional 0 < alpha < 1"
    if not (type(starts) is type(misses) is int and starts > 0 and 0 <= misses <= starts
            and type(alpha) is Q):
        raise ValueError(message)
    alpha = _fraction(alpha)
    if not 0 < alpha < 1:
        raise ValueError(message)
    steps = 34+horizon.bit_length()
    lo = _lower_success(starts,misses,alpha/2,steps)
    hi = 1-_lower_success(starts,starts-misses,alpha/2,steps)
    return from_interval(duration,horizon,cap,lo,hi)
