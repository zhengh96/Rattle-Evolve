"""Single-duration miss observations under stationary reversible sampling.

The nonconstant spectrum must be in [0, cap]. In particular cap must be
justified separately. A fitted lag correlation is not a spectral upper bound.
"""
from fractions import Fraction as Q


def _validate(duration, horizon, cap):
    if not (type(duration) is type(horizon) is int and 1 <= duration <= horizon
            and type(cap) is Q and 0 < cap < 1):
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
    _validate(duration,horizon,cap)
    if not (type(lower) in (Q,int) and type(upper) in (Q,int) and 0 <= lower <= upper <= 1):
        raise ValueError("use ordered rational endpoints in [0,1]")
    lower, upper = Q(lower), Q(upper)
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

    def below(p):
        # P(X >= x) < tail iff the unnormalized left sum exceeds
        # (1-tail)*denominator**n. Every ratio update is integral.
        a,d = p.numerator,p.denominator
        b = d-a
        term = total = b**n
        for j in range(1,x):
            term = term*(n+1-j)*a//(j*b)
            total += term
        return total*tail.denominator > (tail.denominator-tail.numerator)*d**n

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
    _validate(duration,horizon,cap)
    if not (type(starts) is type(misses) is int and starts > 0 and 0 <= misses <= starts
            and type(alpha) is Q and 0 < alpha < 1):
        raise ValueError("expected 0 <= misses <= starts, positive starts and fractional 0 < alpha < 1")
    steps = 34+horizon.bit_length()
    lo = _lower_success(starts,misses,alpha/2,steps)
    hi = 1-_lower_success(starts,starts-misses,alpha/2,steps)
    return from_interval(duration,horizon,cap,lo,hi)
