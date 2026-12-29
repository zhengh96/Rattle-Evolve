"""Paired analytic controls for an equal-count multistate equilibrium fit."""
import math
from fractions import Fraction
from typing import NamedTuple


class Result(NamedTuple):
    high: int
    spacing: float
    status: str
    max_contrast_error: float | None
    max_weight_error: float | None


def _panel(k, high, step):
    offsets = tuple(j / 8 if high <= 2**44 else 0.0 for j in range(k))
    values = [j * step for j in range(k)]
    values[-2] = float(high)
    # All input additions are exact in binary64. The offset vanishes in the
    # extreme pair since an eighth would not survive addition to 2**70.
    u = tuple(tuple(values[(j-i) % k] + offsets[j] for j in range(k)) for i in range(k))
    weights = [math.exp(-x) for x in values]
    total = math.fsum(weights)
    return u, offsets, [w / total for w in weights]


def _vector(row, k):
    v = tuple(map(float, row))
    if len(v) != k or not all(map(math.isfinite, v)):
        raise ValueError("expected one finite real value per state")
    return v


def check(fit, *, states: int = 11) -> tuple[Result, ...]:
    """Run six equal-count MBAR panels against a user-supplied fit.

    fit receives reduced potentials as immutable sample rows, one sample
    from each state in order. Return (f, W) with W indexed by sample, state,
    or None if declining the panel. Solver exceptions propagate.
    """
    if type(states) is not int or not 3 <= states <= 64:
        raise ValueError("expected 3 to 64 states")
    out = []
    for high in (1000, 2**44, 2**70):
        for step in (.5, 21845 / 65536):
            u, offsets, expected = _panel(states, high, step)
            result = fit(u)
            if result is None:
                out.append(Result(high, step, "declined", None, None))
                continue
            shifts, weights = result
            f = _vector(shifts, states)
            w = tuple(_vector(row, states) for row in weights)
            if len(w) != states or any(x < 0 or x > 1 for row in w for x in row):
                raise ValueError("expected one row of probabilities per sample")
            # Subtract in exact dyadics so a huge common offset in the result
            # cannot erase the known contrast in the checker itself.
            errors = [Fraction(f[i]) - Fraction(offsets[i]) for i in range(states)]
            contrast = float(max(errors) - min(errors))
            weight = max(abs(x - expected[(j-i) % states])
                         for i, row in enumerate(w) for j, x in enumerate(row))
            status = "pass" if max(contrast, weight) <= 1.e-10 else "fail"
            out.append(Result(high, step, status, contrast, weight))
    return tuple(out)
