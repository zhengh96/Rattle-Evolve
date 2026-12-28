"""One exact marginal draw from a random prepaid bank. Standard library only.

Bank rows must be iid P, drawn independently of the fixed Q and selection policy.
The output is Q after integrating over the bank, not conditional on its contents.
Use each independent bank once. Given the whole bank of keys, each response
must still have the new experiment's law for its own key. Keep all selection
randomness independent of responses. Never filter on outcomes or costs.
"""

from fractions import Fraction
from typing import NamedTuple


class Result(NamedTuple):
    key: object
    index: int | None
    fresh_proposals: int


def _exact(w):
    if not isinstance(w, Fraction):
        raise TypeError("expected a Fraction")
    value = Fraction(int(w.numerator), int(w.denominator))
    if value < 0:
        raise ValueError("negative likelihood ratio")
    return value


def select(weights):
    """Index probabilities given this bank. Remaining mass goes to retry."""
    weights = tuple(map(_exact, weights))
    if not weights:
        raise ValueError("empty bank")
    divisor = max(len(weights), sum(weights))
    return tuple(w / divisor for w in weights)


def retry(target, others):
    """Acceptance mass for an independent Q proposal padded by m-1 fresh P draws."""
    others = tuple(map(_exact, others))
    if target is None:  # P=0 at this Q-supported key
        return Fraction(1)
    target = _exact(target)
    if target <= 0:
        raise ValueError("Q proposals require positive Fraction Q/P or None for Q-only")
    return max(Fraction(0), 1 - (len(others) + 1) / (target + sum(others)))


def _flip(rng, p):
    return p == 1 or (p > 0 and rng.randrange(p.denominator) < p.numerator)


def take(bank, draw_p, draw_q, ratio, rng):
    """draw_p/draw_q generate cheap keys only. Pay for a continuation iff index is None.

    ratio(key) must return an exact Fraction Q/P, or None for an exclusively Q key.
    Use independent randomness for every call, including auxiliary P proposals.
    Almost sure termination under the stated laws, with no worst-case time limit.
    """
    bank = tuple(bank)
    prob = select(ratio(x) for x in bank)
    left = Fraction(1)
    for i, a in enumerate(prob):
        if _flip(rng, a / left):
            return Result(bank[i], i, 0)
        left -= a
    tries = 0
    while True:
        tries += 1
        y = draw_q()
        accept = retry(ratio(y), tuple(ratio(draw_p()) for _ in range(len(bank) - 1)))
        if _flip(rng, accept):
            return Result(y, None, tries)


def bounded(bank, draw_q, ratio, rng, upper):
    """Use only if Q is supported by P and upper bounds Q/P on the entire domain.

    The checks below cover the observed bank only. The caller must prove the bound.
    """
    upper = _exact(upper)
    if upper < 1:
        raise ValueError("the global bound must be at least one")
    bank = tuple(bank)
    if not bank:
        raise ValueError("empty bank")
    weights = tuple(_exact(ratio(x)) for x in bank)
    if max(weights) > upper:
        raise ValueError("observed weight exceeds the supplied bound")
    for i, w in enumerate(weights):
        if _flip(rng, w / upper):
            return Result(bank[i], i, 0)
    return Result(draw_q(), None, 1)
