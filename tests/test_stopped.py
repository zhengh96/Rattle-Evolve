"""Exact finite branch checks. No statistical tolerances."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import unittest

from rattle_evolve.stopped import Stop, replay


class Request(Exception):
    pass


def branches(sources, k, prefix=()):
    """Exhaust the implementation's finite integer choices with rational mass."""
    choices = iter(prefix)

    def pick(stop):
        try:
            limit, value = next(choices)
        except StopIteration:
            raise Request(stop) from None
        if limit != stop:
            raise AssertionError("non-reproducible choice")
        return value

    try:
        return {replay(sources, k, pick): Q(1)}
    except Request as request:
        limit, = request.args
    total = defaultdict(Q)
    for i in range(limit):
        for event, mass in branches(sources, k, prefix + ((limit, i),)).items():
            total[event] += mass/limit
    return dict(total)


def strings(s):
    for accepted in combinations(range(s.trials-1), s.hits-1):
        yield tuple(j in accepted for j in range(s.trials-1)) + (True,)


def oracle(a, b):
    # Enumerate both complete records, then all fixed-length source schedules.
    ways = list(product(strings(a), strings(b)))
    result = defaultdict(Q)
    length = a.trials+b.trials-1
    for streams in ways:
        for schedule in product(range(2), repeat=length):
            prob = Q(1, len(ways))
            next_index, mark, out = [0, 0], [0, 0], []
            for i in schedule:
                prob *= Q((a,b)[i].mass, a.mass+b.mass)
                if len(out) < 2:
                    if streams[i][next_index[i]]:
                        out.append((i, mark[i]))
                        mark[i] += 1
                    next_index[i] += 1
            result[tuple(out)] += prob
    return dict(result)


class TestStopped(unittest.TestCase):
    def test_complete_conditional_law(self):
        a, b = Stop(2,3,2), Stop(3,4,1)
        got = branches([a,b], 2)
        self.assertEqual(got, oracle(a,b))
        self.assertEqual(sum(got.values()), 1)
        self.assertEqual(len(got), 4)

    def test_repeated_use_of_one_archive(self):
        a,b = Stop(1,1,1),Stop(1,2,1)
        self.assertEqual(branches([a,b], 1)[((0,0),)], Q(3,4))
        self.assertEqual(branches([b,a], 1)[((0,0),)], Q(1,4))

    def test_no_float_cutoff(self):
        self.assertEqual(replay([Stop(1,1,2**200), Stop(1,1,1)], 1, lambda n:n-1), ((1,0),))

    def test_invalid(self):
        for r in [(0,0,1),(3,2,1),(1,1,0),(True,2,1),(1,1.,1),(1,1,False)]:
            with self.assertRaises(ValueError):
                Stop(*r)
        a,b = Stop(1,3,1),Stop(2,2,2)
        for sources, k in [([],1),([a,b],2),([a],True),([b],0),([a],1.)]:
            with self.assertRaises(ValueError):
                replay(sources,k,lambda n:0)
        for bad in [lambda n:n,lambda n:-1,lambda n:True]:
            with self.assertRaises(ValueError):
                replay([a,b],1,bad)

    def test_normalizing_unbiased_estimates_can_bias_labels(self):
        # Stop on hit two. A always succeeds. B has probability one half.
        # Retaining only 2 <= T_B <= 10 suffices for this lower bound.
        lower = sum(Q(t-1, 2**t)*Q(t-1,t) for t in range(2,11))
        self.assertGreater(lower, Q(2,3))
