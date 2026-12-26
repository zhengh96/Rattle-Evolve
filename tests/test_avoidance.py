from fractions import Fraction as Q
import unittest

from rattle_evolve.avoidance import bounds


class Avoidance(unittest.TestCase):
    def test_only_prevalence(self):
        a, cap = Q(4, 5), Q(3, 5)
        for n in (1, 2, 7, 16):
            self.assertEqual(bounds([a], cap, n),
                             (a**n, a * (cap+(1-cap)*a)**(n-1)))

    def test_singular_prefix(self):
        a, cap = Q(4, 5), Q(3, 5)
        s = cap + (1-cap)*a
        for seq in ([a, a*a, a**3, a**4], [a, a*s, a*s**2, a*s**3]):
            last = a * (seq[1]/a)**9
            self.assertEqual(bounds(seq, cap, 10), (last, last))
            with self.assertRaises(ValueError):
                bounds(seq+[0], cap, 10)
        self.assertEqual(bounds([0], cap, 6), (0, 0))
        self.assertEqual(bounds([1, 1], cap, 6), (1, 1))

    def test_three_hidden_states(self):
        # Uniform, symmetric. Eigenvalues 1, 2/5, 1/5.
        # Miss on states zero and one, kill paths entering state two.
        transition = [[Q(3, 5), Q(1, 5)], [Q(1, 5), Q(1, 2)]]
        v = [Q(1, 3), Q(1, 3)]
        seq = []
        for _ in range(12):
            seq.append(sum(v))
            v = [sum(a*b for a,b in zip(v,col)) for col in transition]
        for size in range(1, 8):
            lo, hi = bounds(seq[:size], Q(2, 5), 12)
            self.assertLessEqual(lo, seq[-1])
            self.assertGreaterEqual(hi, seq[-1])
            if size >= 4:
                self.assertEqual(lo, hi)

    def test_compatible_empirical_pair_does_not_identify_the_model(self):
        # MM, MH, HM, HH can occur once each under either chain.
        cap = Q(1, 2)
        iid = Q(1, 2)**16
        sticky = Q(1, 2)*Q(3, 4)**15
        self.assertEqual(bounds([cap,Q(1, 4)],cap,16), (iid, iid))
        self.assertEqual(bounds([cap,Q(3, 8)],cap,16), (sticky, sticky))
        self.assertGreater(sticky, 400*iid)

    def test_invalid(self):
        for prefix,cap,n in [([], Q(1, 2), 4), ([1.0], Q(1, 2), 4),
                              ([True], Q(1, 2), 4), ([1], 1, 3),
                              ([0], 0, 3), ([1], Q(1, 2), 0),
                              ([Q(1, 2), Q(2, 5)], Q(1, 2), 4),
                              ([Q(1, 2), Q(1, 5)], Q(1, 2), 4),
                              ([Q(6, 5)], Q(1, 2), 4)]:
            with self.assertRaises(ValueError):
                bounds(prefix, cap, n)
