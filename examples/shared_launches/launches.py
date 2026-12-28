"""Exact, equal-price launch counts for two equal panels. See README.md."""
from fractions import Fraction
from operator import index


def _count(x, minimum=0):
    if type(x) is not int or x < minimum:
        raise ValueError(f"expected an integer >= {minimum}")


def _probability(x):
    if type(x) is not Fraction:
        raise ValueError("use an exact Fraction strictly between zero and one")
    x = Fraction(index(x.numerator), index(x.denominator))
    if not 0 < x < 1:
        raise ValueError("use an exact Fraction strictly between zero and one")
    return x


def pair_risk(a, b, ratio):
    """Worst probability of all high observations for a fixed count pair."""
    _count(a)
    _count(b)
    ratio = _probability(ratio)
    if not a+b:
        return Fraction(1)
    a, b = max(a, b), min(a, b)
    x = min(Fraction(1), 2*ratio*a/(a+b))
    return x**a * (2*ratio-x)**b


def risk(d, total, ratio, *, conditional=False):
    """Minimax marginal error, averaging over the seed or fixing every seed.

    conditional=True fixes all external randomness before any observations.
    Conditioning on the final counts of an adaptive design is different.
    """
    _count(d, 1)
    _count(total)
    ratio = _probability(ratio)
    if type(conditional) is not bool:
        raise ValueError("conditional must be a boolean")
    n, remainder = divmod(total, d)
    if conditional:
        return pair_risk(n//2, n-n//2, ratio)
    return ratio**n * (d-remainder + remainder*ratio) / d


def budget(d, ratio, alpha, *, conditional=False):
    """Minimum total for mean bound / target. See risk for the seed rule."""
    alpha = _probability(alpha)
    low, high = 0, 1
    while risk(d, high, ratio, conditional=conditional) > alpha:
        low, high = high, 2*high
    while high-low > 1:
        mid = (low+high)//2
        if risk(d, mid, ratio, conditional=conditional) <= alpha:
            high = mid
        else:
            low = mid
    return high


def allocation(d, total, seed):
    """Draw seed uniformly from range(2*d), once, independently of all data."""
    _count(d, 1)
    _count(total)
    _count(seed)
    if seed >= 2*d:
        raise ValueError("seed outside schedule support")
    flip, offset = divmod(seed, d)
    base, extra = divmod(total, 2*d)

    def panel(n):
        return tuple(base + int((i-offset) % d < n) for i in range(d))

    sides = panel(min(extra, d)), panel(max(0, extra-d))
    return sides[::-1] if flip else sides


if __name__ == "__main__":
    for mode in (False, True):
        r = Fraction(2, 3)
        cost = budget(5, r, Fraction(1, 20), conditional=mode)
        print("Per seed" if mode else "Before draw", cost,
              "risk", risk(5, cost, r, conditional=mode))
