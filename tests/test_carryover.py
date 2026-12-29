from fractions import Fraction as Q
import unittest

from rattle_evolve.carryover import probe


class Transfer(unittest.TestCase):
    def test_both_orders_and_repeated_controls(self):
        runs = []
        def factory():
            requests = []
            runs.append(requests)
            def read(label):
                requests.append(label)
                return [10.0, requests[0]]
            return read
        result = probe(factory, [0, Q(1,4)])
        self.assertEqual(runs, [[0,0],[1,1],[0,1],[1,0]])
        self.assertEqual((result.forward, result.reverse), ("previous","previous"))
        self.assertEqual(result.traces[3], ((10,1),(10,1)))

    def test_other_direction_and_unexpected_value(self):
        def factory():
            last = []
            def read(label):
                last.append(label)
                return [3 if last==[0,1] else label]
            return read
        r = probe(factory,[0])
        self.assertEqual((r.forward,r.reverse),("neither","requested"))

    def test_buffers_are_snapshotted(self):
        def factory():
            a = []
            def read(label):
                a[:] = [label]
                return a
            return read
        r = probe(factory,[0])
        self.assertEqual((r.forward,r.reverse),("requested","requested"))

    def test_drift_and_ambiguous_controls(self):
        index = iter([0,0,1,1,0,1,1,3])
        r = probe(lambda: lambda s: [next(index)], [0])
        self.assertEqual((r.forward,r.reverse),("requested","neither"))
        for data in ([0,1,1,1,0,1,1,0], [0,0,1,1,0,1,2,0]):
            seq = iter(data)
            r = probe(lambda: lambda s: [next(seq)], [0])
            self.assertEqual((r.forward,r.reverse),("unstable","unstable"))
        r = probe(lambda: lambda s: [s], [0.5])
        self.assertEqual((r.forward,r.reverse),("indistinguishable",)*2)

    def test_inclusive_tolerance_and_large_values(self):
        seq = iter([0,0,1,1,0,Q(1,4),1,Q(3,4)])
        r = probe(lambda: lambda s: [next(seq)], [Q(1,4)])
        self.assertEqual((r.forward,r.reverse),("previous","previous"))
        r = probe(lambda: lambda s: [(2*s-1)*1.e308], [1.e307])
        self.assertEqual(r.reverse,"requested")

    def test_bad_data_and_factory(self):
        for a in ([],[-1],[float("nan")],[float("inf")],[True],["2"]):
            with self.assertRaises((TypeError,ValueError)):
                probe(lambda: lambda s: [s], a)
        for a in ([],[1,2],[False],[float("nan")],[float("-inf")],["3"]):
            with self.assertRaises((TypeError,ValueError)):
                probe(lambda: lambda s: a, [0])
        same = lambda label: [label]
        with self.assertRaises(ValueError):
            probe(lambda: same,[0])
