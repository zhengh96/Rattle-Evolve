from itertools import product
import unittest

from rattle_evolve.reported import Assignment, Conflict, solve, verify


class Reported(unittest.TestCase):
    def test_arbitrary_narrowing_is_insufficient_for_robustness(self):
        base = [("fixed","x","y",0,0)]
        def possible(lo,hi):
            return isinstance(solve(base+[("uncertain","x","y",lo,hi)]),Assignment)
        self.assertTrue(possible(0,1))
        self.assertTrue(possible(0,2))
        self.assertFalse(possible(1,3))
        self.assertFalse(possible(1,2))  # intersection
        self.assertTrue(possible(0,3))    # enclosing interval

    def test_old_assignment_fails_but_revised_problem_has_a_solution(self):
        rows = [("first","x","y",0,1)]
        earlier = Assignment({"x":0, "y":0})
        verify(rows, earlier)
        revised = rows + [("second","x","y",1,2)]
        with self.assertRaises(ValueError):
            verify(revised,earlier)
        self.assertIsInstance(solve(revised),Assignment)

    def test_no_unrequested_pair(self):
        # Two instruments agree on the two requested differences.
        rows = [("m1","a","b",2,2), ("m2","b","a",-2,-2),
                ("n1","c","d",1,1), ("n2","c","d",1,1)]
        answer = solve(rows)
        self.assertIsInstance(answer, Assignment)
        verify(rows, answer)
        extra = [("mix1","c","a",4,4), ("mix2","c","a",3,3)]
        self.assertIsInstance(solve(rows + extra), Conflict)

    def test_incompatible_triangle(self):
        rows = [("ab","a","b",1,2), ("bc","b","c",1,2), ("ac","a","c",0,1)]
        proof = solve(iter(rows))
        self.assertIsInstance(proof, Conflict)
        self.assertEqual(len(proof.steps), 3)
        verify(rows, proof)
        with self.assertRaises(ValueError):
            verify(rows, Conflict(proof.steps[:-1]))
        edited = rows[:-1]+[("ac","a","c",0,2)]
        with self.assertRaises(ValueError):
            verify(edited, proof)
        self.assertIsInstance(solve(edited), Assignment)

    def test_parallel_and_self(self):
        huge = 10**50
        rows = [("a","x","y",huge,huge+2), ("b","x","y",huge+1,huge+1)]
        result = solve(rows+[("equal","x","x",-2,0)])
        self.assertEqual(result.values["x"]-result.values["y"], huge+1)
        self.assertIsInstance(solve(rows+[("self","z","z",1,3)]), Conflict)
        self.assertIsInstance(solve(rows+[("rev","y","x",-huge,-huge)]), Conflict)
        for fake in [Assignment({"x": huge, "y":0}), Assignment({"x":0}),
                     Assignment({"x": huge+1, "y":False}), Conflict(()),
                     Conflict((("a",0),)), Conflict((("bad",1),))]:
            with self.assertRaises(ValueError):
                verify(rows,fake)

    def test_bad_inputs(self):
        row = ("r","a","b",0,2)
        for rows in [[],[row,row],[row[:-1]],[("","x","x",0,1)],["abc12"],
                     [("a","z","x",True,1)],[("a","b"," ",1,1)],
                     [("r","u","v",1,0)],[("r","u","v",0,1.)]]:
            with self.assertRaises(ValueError):
                solve(rows)

    def test_small_oracle(self):
        for a,b,c in product(range(-2,3),repeat=3):
            rows = [("1","a","b",a,a+1), ("2","b","c",b,b), ("3","a","c",c-1,c)]
            possible = any(a<=x-y<=a+1 and y==b and c-1<=x<=c
                           for x,y in product(range(-5,6),repeat=2))
            result = solve(rows)
            self.assertEqual(isinstance(result,Assignment),possible)
            verify(rows,result)
