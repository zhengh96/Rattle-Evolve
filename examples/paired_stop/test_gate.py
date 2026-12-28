from fractions import Fraction as Q
import math
import unittest

from gate import witness, verifies

CFG = dict(n=4, rt=1, mean=Q(1,100), kish=2, delete_one=True)


class Prefix(unittest.TestCase):
    def test_shift_and_reverse(self):
        p = [(16,1),(17,3)]
        for pairs in [p, [(-y,-x) for x,y in p], [(x+10**30,y+10**30) for x,y in p]]:
            m = witness(pairs, **CFG)
            self.assertIsNotNone(m)
            self.assertTrue(verifies(pairs, m, **CFG))
            self.assertFalse(verifies(pairs, min(x for x,y in pairs), **CFG))
            self.assertIsNotNone(witness(pairs, gap_only=True, **CFG))

    def test_medial_band_needs_second_work(self):
        p = [(5,-5),(20,-20)]
        self.assertIsNone(witness(p, gap_only=True, **CFG))
        self.assertEqual(witness(p, **CFG), 0)
        self.assertIsNone(witness([(5,-5)]*2, **CFG))
        # Asymmetric: a midpoint-only test misses this case.
        p = [(5,-5),(20,-5)]
        self.assertFalse(verifies(p, 0, **CFG))
        self.assertIsNotNone(witness(p, **CFG))

    def test_required_conditions(self):
        p = [(1e10,-1e10)]*2
        self.assertIsNotNone(witness(p, **CFG))
        self.assertIsNone(witness(p, **dict(CFG, delete_one=False)))
        self.assertIsNone(witness(p, **dict(CFG, kish=None)))
        self.assertIsNone(witness(p[:1], **CFG))
        self.assertIsNone(witness(p+p, **CFG))
        self.assertIsNone(witness([(0,0)]*2, **CFG))
        self.assertIsNone(witness([(0,10)]*2, **CFG))
        self.assertFalse(verifies(p, 0, **dict(CFG, delete_one=False)))

    def test_other_counts(self):
        cfg = dict(n=9,rt=2.1,kish=4,mean=Q(1,100),delete_one=True)
        p = [(27,-27)]*5
        self.assertIsNotNone(witness(p, **cfg))
        self.assertIsNone(witness(p[:-1], **cfg))
        self.assertIsNone(witness(p, **dict(cfg,mean=Q(1,5))))

    def test_strict_comparison(self):
        boundary = 2*math.log(199)
        for offset, stop in [(-1e-10, False),(1e-10,True)]:
            p = [(boundary+offset,0)]*2
            self.assertEqual(witness(p, **CFG) is not None, stop)

    def test_small_required_means(self):
        for power in (12, 100, 320):
            p = [(3*power+4, -3*power-4)] * 2
            cfg = dict(CFG, mean=Q(1,10**power))
            self.assertIsNotNone(witness(p, **cfg))
            self.assertTrue(verifies(p, 0, **cfg))
            self.assertIsNone(witness([(power,-power)]*2, **cfg))
        # There is still a finite numerical budget. This check abstains.
        self.assertIsNone(witness([(2000,-2000)]*2, **dict(CFG,mean=Q(1,10**800))))

    def test_fail_closed_on_malformed(self):
        p = [(100,-100)]*2
        for update in [dict(rt=0),dict(rt=math.inf),dict(delete_one=1),dict(mean=0),
                       dict(kish=1.5),dict(kish=True),dict(n=3),dict(n=4.0)]:
            with self.assertRaises((TypeError,ValueError)):
                witness(p, **dict(CFG,**update))
        for rows in [[(math.nan,0)]*2,[(0,False)]*2,[("100",0)]*2,[(0,)]*2,p+p+p]:
            with self.assertRaises((TypeError,ValueError)):
                witness(rows,**CFG)


if __name__ == "__main__":
    unittest.main()
