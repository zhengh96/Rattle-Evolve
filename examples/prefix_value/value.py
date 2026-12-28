"""Exact break-even test for linear estimation on a finite joint law."""
from dataclasses import dataclass
from fractions import Fraction as F
from operator import index


def _number(x):
    if type(x) not in (int, F):
        raise ValueError("use integers or fractions")
    # F(x) can preserve fixed-width components, including in comparisons.
    return F(index(x.numerator),index(x.denominator))


@dataclass(frozen=True)
class Check:
    gap: tuple[F, F, F]
    helps_at: F | None

    def at(self, ratio):
        c, b, a = self.gap
        r = _number(ratio)
        return c + r * (b + a*r)


def _witness(gap, low, high):
    """Locate any strict violation, including on the unbounded right tail."""
    c, b, a = gap
    value = c + low*(b + low*a)
    if value < 0:
        return low
    if high is not None and c + high*(b + high*a) < 0:
        return high
    if a > 0:
        vertex = -b/(2*a)
        if vertex > low and (high is None or vertex < high) and 2*c + vertex*b < 0:
            return vertex
    if high is None:
        if a < 0:
            return low + 1 + (abs(b+2*a*low)+value+1)/(-a)
        if a == 0 and b < 0:
            return low + 1 + value/(-b)
    return None


def _dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def _moments(x, y):
    n = len(x)
    return _dot(x,x)/n, -2*_dot(x,y)/n, _dot(y,y)/n


def _project(x, y, features):
    """Accumulate projection covariance along orthogonal axes."""
    basis = []
    parts = [F(0)]*3
    for col in features:
        for vec, norm in basis:
            coef = _dot(col,vec)/norm
            col = [a-coef*b for a,b in zip(col,vec)]
        norm = _dot(col,col)
        if norm:
            basis.append((col,norm))
            ax, ay = _dot(x,col), _dot(y,col)
            for k, term in enumerate((ax*ax,-2*ax*ay,ay*ay)):
                parts[k] += term/(norm*len(x))
    return parts


def screen(rows, groups, full_cost, *, low=0, high=None):
    """Rows are (A, B, feature_0, ...), groups are (price, feature indices).

    Each full purchase observes the entire row. Each partial purchase observes
    one group from an independent row. The interval is closed, high=None
    allows arbitrarily large ratios. See README for the estimator class.
    """
    price = _number(full_cost)
    lo = _number(low)
    hi = _number(high) if high is not None else None
    if price <= 0 or lo < 0 or (hi is not None and hi < lo):
        raise ValueError("invalid full price or ratio interval")
    data = [tuple(map(_number,row)) for row in rows]
    if len(data) < 2 or len(data[0]) < 3:
        raise ValueError("need two rows and at least one auxiliary column")
    cols = []
    for col in zip(*data,strict=True):
        avg = sum(col)/len(col)
        cols.append([x-avg for x in col])
    x, y, *aux = cols
    target = _moments(x,y)
    out = []
    for cost, indices in groups:
        cost = _number(cost)
        ids = tuple(indices)
        if cost <= 0 or not ids or any(type(i) is not int or not 0 <= i < len(aux) for i in ids):
            raise ValueError("expected a positive cost and valid feature indices")
        if len(set(ids)) != len(ids):
            raise ValueError("duplicate index in group")
        proj = _project(x,y,(aux[i] for i in ids))
        gap = tuple(cost*u-price*v for u,v in zip(target,proj))
        out.append(Check(gap,_witness(gap,lo,hi)))
    if not out:
        raise ValueError("empty group list")
    return tuple(out)
