"""Exact sampling risk for fixed, randomized plans over equal groups."""
from dataclasses import dataclass
from fractions import Fraction

from ._exact import _fraction

Scalar = int | Fraction


def _rational(x: Scalar) -> Fraction:
    if type(x) not in (int, Fraction):
        raise TypeError("supply an int or Fraction")
    return _fraction(x)


def _unit(x: Scalar) -> Fraction:
    q = _rational(x)
    if not 0 <= q <= 1:
        raise ValueError("expected a fraction in [0, 1]")
    return q


@dataclass(frozen=True)
class Plan:
    """Permute groups, sample each indicated count and weight its sample mean."""

    chance: Scalar
    counts: tuple[int, ...]
    weights: tuple[Scalar, ...]


@dataclass(frozen=True)
class Risk:
    """Multipliers of between-group and within-group population variance."""

    between: Fraction
    within: Fraction
    maximum_cost: int
    expected_cost: Fraction

    @property
    def worst(self) -> Fraction:
        """Sharp uniform bound for design MSE divided by total variance."""
        return max(_rational(self.between), _rational(self.within))

    def loss(self, share: Scalar) -> Fraction:
        """Normalized MSE given the between-group share of nonzero variance."""
        within = _rational(self.within)
        return within + _unit(share) * (_rational(self.between) - within)

    def bounds(self, low: Scalar, high: Scalar) -> tuple[Fraction, Fraction]:
        """Range of normalized MSE across a closed interval of shares."""
        low, high = _unit(low), _unit(high)
        if low > high:
            raise ValueError("reversed interval")
        first, last = self.loss(low), self.loss(high)
        return min(first, last), max(first, last)


def audit(groups: int, runs: int, setup: int, budget: int,
          plans: tuple[Plan, ...]) -> Risk:
    """Evaluate a prespecified mixture. Every branch pays setup plus unit reads.

    All groups have the same size. Group selection is uniformly permuted,
    then each group is sampled independently, uniformly without replacement.
    Weights may be signed. They must sum to one in each plan.
    """
    if any(type(n) is not int for n in (groups, runs, setup, budget)):
        raise TypeError("dimensions and charges must be integers")
    if min(groups, runs) < 2 or min(setup, budget) < 0:
        raise ValueError("need at least two groups and runs and nonnegative charges")
    if type(plans) is not tuple:
        raise TypeError("plans must be a tuple")
    total = between = within = expected = Fraction(0)
    maximum = 0
    for plan in plans:
        if type(plan) is not Plan:
            raise TypeError("each entry must be a Plan")
        chance = _unit(plan.chance)
        counts = plan.counts
        if type(counts) is not tuple or type(plan.weights) is not tuple:
            raise TypeError("counts and weights must be tuples")
        if not 1 <= len(counts) == len(plan.weights) <= groups:
            raise ValueError("one count and one weight per visited group required")
        if any(type(n) is not int or not 1 <= n <= runs for n in counts):
            raise ValueError("each sample size must be an integer from 1 to runs")
        weights = tuple(map(_rational, plan.weights))
        if sum(weights) != 1:
            raise ValueError("weights must sum to one in every plan")
        cost = setup * len(counts) + sum(counts)
        if cost > budget:
            raise ValueError("plan exceeds the budget")
        if chance:
            maximum = max(maximum, cost)
        total += chance
        expected += chance * cost
        squared = tuple(w * w for w in weights)
        between += chance * (groups * sum(squared) - 1) / (groups - 1)
        within += chance * sum(
            w2 * (runs - n) / (n * (runs - 1))
            for n, w2 in zip(counts, squared, strict=True)
        )
    if total != 1:
        raise ValueError("plan probabilities must sum to one")
    return Risk(between, within, maximum, expected)
