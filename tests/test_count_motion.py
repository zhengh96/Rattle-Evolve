"""Window variance and motion with independent restarts."""
from fractions import Fraction as Q
from itertools import product
import unittest

from rattle_evolve.label_path import count_changes, motion_ratio, variance_floor


class CountMotion(unittest.TestCase):
    def test_units_and_tangent(self):
        args = dict(minimum=Q(1, 2), variance_upper=1)
        # delta=1. A trajectory with n-1 observed transitions.
        self.assertEqual(count_changes(1, 31, **args), Q(450,31))
        self.assertEqual(count_changes(Q(1, 4), 31, **args), 0)
        self.assertEqual(count_changes(1, 31, blocks=31, **args), 0)
        self.assertEqual(motion_ratio(31, blocks=31, **args), 0)
        self.assertEqual(variance_floor(0, 31, minimum=Q(1, 2), blocks=31), 0)
        self.assertEqual(variance_floor(0, 31, minimum=Q(1, 2)), 7)
        # Four times the intercept is the branch point in the inverse.
        self.assertEqual(variance_floor(Q(4,31), 31, minimum=Q(1,2)), 7)
        self.assertEqual(variance_floor(Q(1,2), 31, minimum=Q(1,2)), Q(2495,961))
        self.assertEqual(motion_ratio(31, minimum=Q(1,2), variance_upper=7), Q(4,31))
        self.assertEqual(motion_ratio(31, minimum=Q(1, 2), variance_upper=8), 0)
        self.assertGreater(motion_ratio(31, **args), Q(9, 10))
        for n, blocks in ((3, 1), (31, 1), (31, 2), (101, 7)):
            bound = motion_ratio(n, blocks=blocks, **args)
            for i in range(51,101):
                gap = Q(i,100)
                direct = count_changes(gap, n, blocks=blocks, **args)
                self.assertLessEqual((gap-Q(1,2))*(n-1)*bound, direct)

    def test_actual_finite_chains(self):
        # Independent stationary two-state segments. On each segment the
        # measured score is the label itself, so J = 1/2.
        p = Q(2,5)
        q = p*(1-p)
        for sizes in ((1,2), (10,1), (17,6), (37,19)):
            n = sum(sizes)
            for spectrum in product((Q(-2,3), Q(-1,4), 0, Q(3,4), 1), repeat=2):
                var = flips = 0
                for length, lam in zip(sizes, spectrum):
                    var += length + 2*sum((length-j)*lam**j for j in range(1,length))
                    flips += (length-1)*2*q*(1-lam)
                f = Q(var,n)
                args = dict(minimum=p, blocks=2)
                self.assertLessEqual(count_changes(1,n,variance_upper=f,**args),flips)
                actual = 2*flips/(n-1)
                self.assertLessEqual(motion_ratio(n,variance_upper=f,**args),actual)
                self.assertLessEqual(variance_floor(actual,n,**args),f)

    def test_unequal_lengths_keep_the_offset(self):
        # Check the relaxed quadratic against the uncombined bound
        # even for segment variance ratios far apart.
        for sizes in ((1,3), (1,1,31), (2,7,9), (1,8,71)):
            n, b = sum(sizes), len(sizes)
            w = sum(Q(i*i-1, i) for i in sizes)
            self.assertLess(w, n-Q(b*b,n))
            for fs in product((0,1,4), repeat=b):
                f = Q(sum(i*x for i,x in zip(sizes,fs)),n)
                for p, gap in ((Q(1,2),1),(Q(1,3),Q(3,4))):
                    a = 4*p*(1-p)*gap*gap
                    direct = sum(a*Q(i*i-1,i)/(1+x)-1+Q(1,i)
                                 for i,x in zip(sizes,fs))
                    combined = count_changes(gap,n,minimum=p,variance_upper=f,blocks=b)
                    self.assertLessEqual(combined, max(0,direct))

    def test_hidden_direction_is_not_reversibility(self):
        n = 32
        # A random direction, fixed for a complete tour, reverses under
        # direction flip. Every tour has a constant count and only two boundaries.
        labels = [int(j < n//2) for j in range(n)]
        flips = []
        for start,d in product(range(n),(-1,1)):
            path = [labels[(start+i*d)%n] for i in range(n)]
            self.assertEqual(sum(path), n//2)
            flips.append(sum(x!=y for x,y in zip(path,path[1:])))
        actual = Q(sum(flips),len(flips))
        self.assertGreater(count_changes(1,n,minimum=Q(1,2),variance_upper=0),actual)
        self.assertGreater(variance_floor(2*actual/(n-1),n,minimum=Q(1,2)),0)

    def test_antithetic_starts_break_the_assumption(self):
        # Each length-50 block has an identity kernel. Opposite starts
        # make the total count constant without moving inside either block.
        paths = [([x]*50, [1-x]*50) for x in (0,1)]
        self.assertTrue(all(sum(left)+sum(right)==50 for left,right in paths))
        self.assertGreater(count_changes(1,100,minimum=Q(1,2),variance_upper=0,blocks=2),0)

    def test_installed_guide(self):
        from rattle_evolve.__main__ import guide
        self.assertIn("variance_floor",guide("label_path"))

    def test_treat_as_bounds(self):
        for bad in (True, -1, 0.5, float('nan'), '1'):
            with self.assertRaises(ValueError):
                variance_floor(bad, 50, minimum=Q(1,4))
            with self.assertRaises(ValueError):
                motion_ratio(50, minimum=Q(1,4), variance_upper=bad)
        for bad in (False,0,3.0,6):
            with self.assertRaises(ValueError):
                variance_floor(1,5,minimum=Q(1,2),blocks=bad)
        for n,p,d in ((1,0,1),(True,0,1),(5,1,1),(5,0,2),(5,0,False)):
            with self.assertRaises(ValueError):
                count_changes(d,n,minimum=p,variance_upper=1)
        self.assertEqual(motion_ratio(100,minimum=0,variance_upper=1),0)
