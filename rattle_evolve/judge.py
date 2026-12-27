"""Compare frozen distributions with independent pilot records. See research/judge.md."""
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from fractions import Fraction

from ._exact import _fraction

Histogram = Mapping[int | Fraction, int | Fraction]


@dataclass(frozen=True, slots=True)
class Run:
    """One independent origin. Histograms map scalar locations to masses."""

    origin: str
    before: Histogram
    after: Histogram
    pilot: Histogram


@dataclass(frozen=True, slots=True)
class Audit:
    """CRPS loss reductions in input order and their mean. Positive favors after."""

    by_run: tuple[Fraction, ...]
    mean: Fraction
    pairing_variance: Fraction | None


def _normalize(hist: Histogram) -> dict[Fraction, Fraction]:
    if not isinstance(hist, Mapping):
        raise TypeError("expected location-to-mass mapping")
    masses = {}
    for x, w in hist.items():
        if type(x) not in (int, Fraction) or type(w) not in (int, Fraction):
            raise TypeError("use integer or Fraction locations and masses")
        x, w = _fraction(x), _fraction(w)
        if w < 0:
            raise ValueError("negative mass")
        if w:
            masses[x] = w
    total = sum(masses.values(), Fraction())
    if not total:
        raise ValueError("positive total mass required")
    return {x: w/total for x, w in masses.items()}


def _gain(a, b, p) -> Fraction:
    if a == b:
        return Fraction()
    # Integrate the difference of squared CDF errors on the union of jumps.
    x = sorted(a.keys() | b.keys() | p.keys())
    f = g = h = result = Fraction()
    for left, right in zip(x, x[1:]):
        f += a.get(left, 0)
        g += b.get(left, 0)
        h += p.get(left, 0)
        result += (right-left)*(f-g)*(f+g-2*h)
    return result


def _variance(scores: list[list[Fraction]]) -> Fraction | None:
    n = len(scores)
    if n % 2:
        return None
    if n == 2:
        return Fraction()
    # Remove additive vertex effects, whose sum is fixed in every perfect matching.
    rows = [sum(a)+sum(b) for a,b in zip(scores, zip(*scores))]
    center = sum(rows)/(2*(n-1))
    offsets = [(r-center)/(n-2) for r in rows]
    squares = sum((scores[i][j]+scores[j][i]-offsets[i]-offsets[j])**2
                  for i in range(n) for j in range(i))
    return squares*(n-2)/((n-1)*(n-3)*n*n)


def audit(runs: Iterable[Run]) -> Audit:
    """Score each before-to-after change against all other pilots with equal weight.

    Use independent runs sharing one target law. Freeze each decision using only
    its own run and fixed external information. For even n, pairing_variance
    quantifies sensitivity to choosing one random reciprocal matching of runs.
    """
    origins = set()
    records = []
    for run in runs:
        if not isinstance(run, Run):
            raise TypeError("expected Run objects")
        if not isinstance(run.origin, str) or not run.origin.strip() or run.origin in origins:
            raise ValueError("each run requires a distinct nonempty origin")
        origins.add(run.origin)
        records.append(tuple(_normalize(h) for h in (run.before, run.after, run.pilot)))
    n = len(records)
    if n < 2:
        raise ValueError("need two or more independent origins")
    scores = [[_gain(a,b,p) if i != j else Fraction()
               for j,(_,_,p) in enumerate(records)]
              for i,(a,b,_) in enumerate(records)]
    by_run = tuple(sum(row)/(n-1) for row in scores)
    return Audit(by_run, sum(by_run)/n, _variance(scores))
