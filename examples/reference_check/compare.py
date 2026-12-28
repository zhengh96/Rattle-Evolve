"""Exact paired absolute-error bounds and minimum evidence for a strict ranking."""
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction
from operator import index

Number = int | Fraction


@dataclass(frozen=True)
class Pair:
    key: str
    left: Number
    right: Number
    low: Number
    high: Number
    weight: Number = 1


@dataclass(frozen=True)
class Result:
    low: Fraction
    high: Fraction
    winner: str | None
    certificate: tuple[str, ...] | None


def exact(value: Number) -> Fraction:
    if type(value) not in (int, Fraction):
        raise ValueError("use integers or Fraction values")
    return Fraction(index(value.numerator), index(value.denominator))


def compare(rows: Iterable[Pair], checked: Mapping[str, Number] | None = None) -> Result:
    """Bound left minus right mean loss. A certificate preserves only the strict winner."""
    if checked is not None and not isinstance(checked, Mapping):
        raise ValueError("checked must map row keys to reference values")
    checked = {} if checked is None else dict(checked)
    seen = set()
    lower = upper = mass = Fraction(0)
    reductions = {}
    for row in rows:
        if not isinstance(row, Pair) or not isinstance(row.key, str) or not row.key.strip():
            raise ValueError("each Pair needs a nonempty string key")
        if row.key in seen:
            raise ValueError("duplicate row key")
        seen.add(row.key)
        a, b, lo, hi, w = map(exact, (row.left, row.right, row.low, row.high, row.weight))
        if w <= 0 or lo > hi:
            raise ValueError("require positive weight and ordered bounds")

        def delta(x: Fraction) -> Fraction:
            return w * (abs(a - x) - abs(b - x))

        # Each row uses the same reference for both predictions.
        small, large = sorted((delta(lo), delta(hi)))
        lower += small
        upper += large
        mass += w
        if row.key in checked:
            x = exact(checked.pop(row.key))
            if not lo <= x <= hi:
                raise ValueError("checked reference outside interval")
            value = delta(x)
            reductions[row.key] = (large - value, value - small)
    if not seen or checked:
        raise ValueError("empty panel or unknown reference key")

    low = lower + sum(g[1] for g in reductions.values())
    high = upper - sum(g[0] for g in reductions.values())
    if low <= 0 <= high:
        return Result(low / mass, high / mass, None, None)

    # A gain shrinks the upper bound for a left win or raises the lower for a right win.
    side, gap = (0, upper) if high < 0 else (1, -lower)
    kept = []
    for key in sorted(reductions, key=lambda k: (-reductions[k][side], k)):
        if gap < 0:
            break
        gap -= reductions[key][side]
        kept.append(key)
    return Result(low / mass, high / mass, ("left", "right")[side], tuple(kept))
