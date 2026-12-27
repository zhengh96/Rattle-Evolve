"""Exact finite-mixture and held-out squared-loss checks. Standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import islice, product
from math import factorial, prod
from operator import index


def _exact(value):
    if type(value) not in (int, F):
        raise TypeError("expected int or Fraction")
    return F(index(value.numerator), index(value.denominator))


def _prob(value):
    value = _exact(value)
    if not 0 <= value <= 1:
        raise ValueError("probability outside [0, 1]")
    return value


def _world(world):
    components, x_mixture, target = [], Counter(), Counter()
    total = F(0)
    for weight, law in world:
        weight = _prob(weight)
        total += weight
        atoms = {}
        for (x, y), p in law.items():
            atom = _exact(x), _exact(y)
            if atom in atoms:
                raise ValueError("duplicate normalized observation")
            atoms[atom] = _prob(p)
        if sum(atoms.values()) != 1:
            raise ValueError("unnormalized component law")
        if weight:
            joint = {atom: p for atom, p in atoms.items() if p}
            marginal = Counter()
            for (x, y), p in joint.items():
                marginal[x] += p
                target[y] += weight * p
            x_mixture[frozenset(marginal.items())] += weight
            components.append((weight, joint, marginal))
    if total != 1:
        raise ValueError("unnormalized mixture")
    return components, x_mixture, target


def _joint_distance_squared(left, right, n):
    # Sum of squared differences over all ordered n-tuples. Each pair of
    # product measures contributes the nth power of its one-draw dot product.
    signed = [
        (sign * weight, law)
        for sign, world in ((1, left), (-1, right))
        for weight, law, _ in world
    ]
    return sum(
        a * b * sum(p * v.get(atom, 0) for atom, p in u.items()) ** n
        for a, u in signed
        for b, v in signed
    )


def _strategies(k, policy, components):
    # Verify equivariance on every reachable ordered tuple, including ties.
    by_bag, seen = {}, set()
    for _, _, marginal in components:
        for xs in product(marginal, repeat=k):
            if xs in seen:
                continue
            seen.add(xs)
            ps = tuple(map(_prob, islice(policy(xs), k + 1)))
            if len(ps) != k or sum(ps) != 1:
                raise ValueError("invalid policy vector")
            bag = tuple(sorted(xs))
            reference = by_bag.setdefault(bag, dict(zip(xs, ps)))
            if any(reference[x] != p for x, p in zip(xs, ps)):
                raise ValueError("policy is not permutation equivariant")
    return by_bag


def _gap(k, components, target, strategies):
    loss, chosen, uniform = {}, F(0), F(0)
    for xs, probabilities in strategies.items():
        counts, total = Counter(xs), sum(xs)
        orders = factorial(k) // prod(factorial(n) for n in counts.values())
        for weight, joint, marginal in components:
            if not counts.keys() <= marginal.keys():
                continue
            mass = weight * orders * prod(marginal[x] ** n for x, n in counts.items())
            for (x, y), p in joint.items():
                if x not in counts:
                    continue
                prediction = (total - x + y) / k
                if prediction not in loss:
                    loss[prediction] = sum(
                        q * (prediction - z) ** 2 for z, q in target.items() if q
                    )
                # Conditional Y of one index, times its multiplicity in this bag.
                term = mass * counts[x] * p / marginal[x] * loss[prediction]
                chosen += probabilities[x] * term
                uniform += term / k
    return chosen - uniform


def verify(k, policy, w1, w2, r):
    """Return policy-minus-uniform gaps, rejecting invalid witness pairs."""
    if any(type(n) is not int or n < 1 for n in (k, r)):
        raise ValueError("k and r must be positive integers")
    a, xa, ya = _world(w1)
    b, xb, yb = _world(w2)
    if xa != xb:
        raise ValueError("different mixing distributions over X laws")
    if _joint_distance_squared(a, b, r - 1) != 0:
        raise ValueError("different joint observations at order r-1")
    strategies = _strategies(k, policy, a)
    gaps = _gap(k, a, ya, strategies), _gap(k, b, yb, strategies)
    if gaps[0] * gaps[1] >= 0:
        raise ValueError(f"gaps do not have strictly opposite signs: {gaps}")
    return gaps
