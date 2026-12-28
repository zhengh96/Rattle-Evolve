"""Construct two positive laws with the same importance-weight second moment."""
from dataclasses import dataclass
from fractions import Fraction
from operator import index


@dataclass(frozen=True)
class Witness:
    other: tuple[Fraction, ...]
    multiplier: Fraction
    moment: Fraction
    before: Fraction
    after: Fraction

    @property
    def ratio(self):
        """Larger expectation divided by smaller, irrespective of direction."""
        return max(self.before, self.after) / min(self.before, self.after)


def _positive(values):
    result = []
    for x in values:
        if type(x) not in (int, Fraction):
            raise ValueError("expected positive integers or fractions")
        x = Fraction(index(x.numerator), index(x.denominator))
        if x <= 0:
            raise ValueError("expected positive integers or fractions")
        result.append(x)
    return tuple(result)


def two_laws(p, q, observable, event):
    """Return an exact alternative, or None if this event gives no separation.

    p and q are strictly positive normalized mass functions on the same finite
    states. Supply a positive observable and a Boolean membership per state.
    Multiply p on the event by a single positive constant and renormalize.
    q stays fixed. A missing witness says nothing about other alternatives.
    """
    p, q, f = map(_positive, (p, q, observable))
    mask = tuple(event)
    if not len(p) == len(q) == len(f) == len(mask) or sum(p) != 1 or sum(q) != 1:
        raise ValueError("lengths must agree and laws must sum to one")
    if any(type(b) is not bool for b in mask) or all(mask) or not any(mask):
        raise ValueError("expected a nonempty proper Boolean event")

    def mass(values):
        return sum(v for v, keep in zip(values, mask) if keep)

    squares = tuple(x*x/y for x,y in zip(p,q))
    moment = sum(squares)
    r = mass(p)
    d = mass(squares) / moment
    if d == r*r:
        return None
    shift = 2*(r-d)/(d-r*r)
    if shift <= -1 or shift == 0:
        return None
    other = tuple(x*(1+shift if keep else 1)/(1+shift*r) for x,keep in zip(p,mask))
    before = sum(x*y for x,y in zip(p,f))
    after = sum(x*y for x,y in zip(other,f))
    if after == before:
        return None
    if sum(other) != 1 or sum(x*x/y for x,y in zip(other,q)) != moment:
        raise ArithmeticError("alternative failed exact verification")
    return Witness(other, 1+shift, moment, before, after)


if __name__ == "__main__":
    n = 10**9
    q0 = Fraction(1,n)
    result = two_laws([q0/2,1-q0/2], [q0,1-q0], [1+n,1], [True,False])
    print(f"Excess second moment = {result.moment-1}")
    print(f"Expected values = {result.before} and {result.after}")
    print(f"Ratio = {result.ratio}")
