"""Certified moments of a random balanced log root. Standard library only."""
from dataclasses import dataclass
from fractions import Fraction
from math import ceil, comb, lcm, prod

from ._exact import _fraction

Number = int | Fraction
Interval = tuple[Fraction, Fraction]


def _positive(x):
    if type(x) in (int, Fraction):
        value = _fraction(x)
        if value > 0:
            return value
    raise ValueError("expected a positive integer or Fraction")


@dataclass(frozen=True)
class Moments:
    """Intervals for E log(x) and Var(log(x)), over independent row choices."""
    mean: Interval
    variance: Interval

    def draws(self, rms: Number) -> tuple[int, int]:
        """Enclose the minimum positive count for the RMS of an iid average."""
        threshold = _positive(rms)**2
        a, b = map(_fraction, self.variance)
        return max(1, ceil(a/threshold)), max(1, ceil(b/threshold))


def _coordinates(rows):
    out = []
    base = 1
    for row in rows:
        support = []
        for pair in row:
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError("expected (cost, weight) pairs")
            c = _positive(pair[0])
            w = pair[1]
            if type(w) is not int or w <= 0:
                raise ValueError("positive integer weights required")
            a = (c-1)/(c+1)
            base = lcm(base, a.denominator)
            support.append((a, w))
        if not support:
            raise ValueError("empty support")
        out.append(support)
    if not out:
        raise ValueError("at least one row is required")
    return [[(int(a*base), w) for a, w in row] for row in out], base


def _translated(table, v):
    """Translate moments by v/(1-v*z) on the triangle k + power <= degree."""
    result = [row.copy() for row in table]
    if not v:
        return result
    for step in range(1, len(result)):
        for k in range(len(result)-1, step-1, -1):
            previous, target = result[k-1], result[k]
            carry = 0
            for j in range(len(target)):
                carry = v * (previous[j] + carry)
                target[j] += carry
    return result


def _coefficients(rows, base, degree):
    # table[k][j] is the coefficient of z^j in the raw moment of
    # (sum_i v_i/(1-v_i*z))^k, scaled by the product of row weight sums.
    table = [[0]*(degree+1-k) for k in range(degree+1)]
    table[0][0] = 1
    for row in rows:
        new = [[0]*len(line) for line in table]
        for v, weight in row:
            for out, line in zip(new, _translated(table, v), strict=True):
                for j, val in enumerate(line):
                    out[j] += val * weight
        table = new

    choose = [[comb(k,j) for j in range(k+1)] for k in range(degree+1)]

    # Lagrange inversion for log(x) and log(x)^2. The latter uses
    # d/du (2 atanh u)^2 = 8 atanh(u)/(1-u^2).
    first = [Fraction(0)]*(degree+1)
    second = Fraction(0)
    weights = table[0][0]
    n = len(rows)
    for d in range(1, degree+1):
        for k in range(d//2+1, d+1):
            term = Fraction(table[k][d-k], weights * base**d * n**k * k)
            j = k-1-d//2
            if d%2:
                first[d] += 2*(-1)**j*choose[k-1][j]*term
            else:
                second += 8*term*sum(Fraction((-1)**i*choose[k-1][i], 2*(j-i)+1)
                                     for i in range(j+1))
    # Retain only orders through degree when squaring the mean series.
    square = sum(first[i]*first[j] for i in range(1, degree, 2)
                 for j in range(1, degree-i+1, 2))
    return sum(first), second-square


def _errors(rows, base, degree):
    # With rare outliers, average the per-realization analytic tail.
    # Pair two independent copies to bound the variance tail.
    q = degree + 1 + degree%2
    e = degree + 2 - degree%2
    weights = prod(sum(w for _,w in row) for row in rows)
    mass = 0
    mean_error = var_error = Fraction(0)
    for v in sorted({abs(v) for row in rows for v,_ in row}):
        new_mass = prod(sum(w for x,w in row if abs(x) <= v) for row in rows)
        if new_mass != mass:
            r = Fraction(v, base)
            mean_error += 2*(new_mass-mass)*r**q/(1-r*r)
            var_error += 10*(new_mass**2-mass**2)*r**e/(1-r*r)
        mass = new_mass
    r = Fraction(max(abs(v) for row in rows for v,_ in row), base)
    return mean_error/weights, min(var_error/weights**2, 5*r**e/(1-r*r))


def moments(rows, *, degree: int) -> Moments:
    """Enclose moments of log x for sum x/(x+c_i) = n/2.

    Each row lists (positive rational cost, positive integer weight) pairs.
    One independent draw per row, proportional to the weights. Use a degree
    of at least two. Check the resulting widths before making a decision.
    Very large denominators and extreme cost ratios can be expensive.
    """
    if type(degree) is not int or degree < 2:
        raise ValueError("degree must be an integer of at least two")
    data, base = _coordinates(rows)
    m, v = _coefficients(data, base, degree)
    dm, dv = _errors(data, base, degree)
    if all(len({x for x,_ in row}) == 1 for row in data):
        dv = Fraction(0)
    return Moments((m-dm, m+dm), (max(Fraction(0), v-dv), v+dv))
