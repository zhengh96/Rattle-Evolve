"""Sharp bounds on one absent contribution to a running count mean."""

from collections.abc import Sequence
from typing import Literal


class Conflict(ValueError):
    """No nonnegative integer contribution satisfies this display model."""


def bounds(counts: Sequence[int | None], ticks: Sequence[int | None], *,
           scale: int, rule: Literal["floor", "one_tick"]) -> tuple[int, int]:
    """Return inclusive integer bounds. Raise Conflict on inconsistent displays.

    Positions count from the start of accumulation. One interior row is
    missing from both sequences. Only ticks may have leading None entries.
    The same display rule must apply throughout the remaining window.
    """
    if type(scale) is not int or scale < 1 or rule not in ("floor", "one_tick"):
        raise ValueError("choose a positive integer scale and a supported rule")
    if len(counts) != len(ticks):
        raise ValueError("align counts and ticks including the gap")
    known = low = 0
    high = None
    past_gap = calibrated = False
    for step, (count, tick) in enumerate(zip(counts, ticks, strict=True), 1):
        if count is None:
            if tick is not None or past_gap or not calibrated:
                raise ValueError("expected one missing row after at least one display")
            past_gap = True
            continue
        if type(count) is not int or count < 0:
            raise ValueError("counts must be nonnegative Python integers")
        known += count
        if tick is None and not calibrated:
            continue
        if type(tick) is not int or tick < 0:
            raise ValueError("ticks must be nonnegative Python integers after display starts")
        calibrated = True
        if rule == "floor":
            start, stop = tick * step, (tick + 1) * step - 1
        else:
            start, stop = (tick - 1) * step, (tick + 1) * step
        if past_gap:
            low = max(low, (start + scale - 1) // scale - known)
            limit = stop // scale - known
            high = limit if high is None else min(high, limit)
            if low > high:
                raise Conflict(f"no possible contribution at step {step}")
        elif not start <= scale * known <= stop:
            raise Conflict(f"known prefix disagrees at step {step}")
    if high is None:
        raise ValueError("require a gap followed by a display")
    return low, high
