from fractions import Fraction as Q
from unittest import TestCase

from rattle_evolve.flow import witness


class FlowTests(TestCase):
    def test_strict_and_equal(self):
        flip = [[0,1],[1,0]]
        self.assertEqual(witness([1,1],flip,2,1),(Q(1),Q(0)))
        self.assertIsNone(witness([1,1],flip,2-Q(1,10**80),1))
        self.assertIsNotNone(witness([1,1],flip,2+Q(1,10**80),1))

    def test_two_blocks(self):
        q = [[0,Q(9,10),Q(1,10),0],[Q(9,10),0,0,Q(1,10)],
             [Q(1,10),0,0,Q(9,10)],[0,Q(1,10),Q(9,10),0]]
        h = witness([1]*4,q,2,4)
        self.assertNotEqual(len(set(h)),1)
        self.assertTrue(all(type(x) is Q for x in h))
        self.assertIsNone(witness((1 for _ in q),map(iter,q),1,6))

    def test_rational_and_scale(self):
        flip = [[0,1],[1,0]]
        tiny = Q(1,10**400)
        self.assertIsNone(witness([1,tiny],flip,1,1))
        self.assertIsNone(witness([1,tiny],flip,tiny,tiny))

    def test_invalid(self):
        flip = [[0,1],[1,0]]
        for mass in ([],[1],[0,1],[-1,2],[1,1,1]):
            with self.assertRaises(ValueError):
                witness(mass,flip,1,1)
        for q in ([],[[1],[1]],[[1,1],[0,1]],[[-1,2],[1,0]]):
            with self.assertRaises(ValueError):
                witness([1,1],q,1,1)
        for cost in ((-1,1),(1,0)):
            with self.assertRaises(ValueError):
                witness([1,1],flip,*cost)
        for bad in (True,.5,"1"):
            with self.assertRaises(TypeError):
                witness([1,bad],flip,1,1)
            with self.assertRaises(TypeError):
                witness([1,1],[[bad,0],[1,0]],1,1)
            with self.assertRaises(TypeError):
                witness([1,1],flip,bad,1)
