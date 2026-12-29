from itertools import combinations, product
import unittest
from unittest.mock import patch

from rattle_evolve.reported import (
    Assignment, Conflict, Packing, pack_conflicts, verify_packing,
)


FIXED = [("ac", "a", "c", 0, 0)]
REQUESTS = [
    ("ab", "a", "b", 1, 1),
    ("bc", "b", "c", 1, 1),
    ("ab2", "a", "b", 1, 1),
    ("bc2", "b", "c", 1, 1),
]
FIRST = Conflict((("ab", 1), ("ac", -1), ("bc", 1)))
SECOND = Conflict((("ab2", 1), ("ac", -1), ("bc2", 1)))


class PackingTests(unittest.TestCase):
    def test_hard_rows_can_be_shared(self):
        proof = pack_conflicts(iter(FIXED), iter(REQUESTS), initial=iter([FIRST]))
        self.assertEqual(len(proof.conflicts), 2)
        # A separately found table can replace a loose lower bound.
        proof = proof._replace(witness=Assignment({"a": 1, "b": 0, "c": 1}))
        with patch("rattle_evolve.reported.solve", side_effect=AssertionError):
            self.assertEqual(verify_packing(FIXED, REQUESTS, proof), (2, 2))

    def test_one_target_cannot_pay_for_two_conflicts(self):
        for bad in (FIRST, Conflict((("ab", 1), ("ac", -1), ("bc2", 1)))):
            proof = Packing(Assignment(dict(a=1, b=0, c=1)), (FIRST,bad))
            with self.assertRaises(ValueError):
                verify_packing(FIXED, REQUESTS, proof)
            with self.assertRaises(ValueError):
                pack_conflicts(FIXED, REQUESTS, initial=(FIRST,bad))

    def test_invalid_inputs_and_tampering(self):
        with self.assertRaises(ValueError):
            pack_conflicts(FIXED, FIXED)
        with self.assertRaises(ValueError):
            pack_conflicts([("bad", "a", "a", 1, 2)], REQUESTS)
        proof = Packing(Assignment(dict(a=1,b=0,c=1)), (FIRST,SECOND))
        for invalid in (
            proof._replace(witness=Assignment(dict(a=1,b=0,c=2))),
            proof._replace(witness=Assignment(dict(a=True,b=0,c=1))),
            proof._replace(witness=Assignment(dict(a=1,c=1))),
            proof._replace(conflicts=(Conflict((("ab",1),)),)),
            proof._replace(conflicts=(Assignment({}),)),
            proof._replace(conflicts=[FIRST]),
            proof._replace(conflicts=(Conflict((("no",1),)),)),
        ):
            with self.assertRaises(ValueError):
                verify_packing(FIXED, REQUESTS, invalid)
        with self.assertRaises(ValueError):
            verify_packing(FIXED+REQUESTS[:2], REQUESTS[2:], proof)

    def test_three_way_conflict_and_disconnected_items(self):
        targets = [("x", "x", "y", 1, 1), ("y", "y", "z", 1, 1),
                   ("z", "z", "x", 1, 1), ("w", "u", "v", 0, 0)]
        for group in combinations(targets[:3], 2):
            self.assertEqual(verify_packing([], group, pack_conflicts([], group)), (2,2))
        p = pack_conflicts([], targets)
        self.assertEqual(verify_packing([], targets, p).upper, 3)
        self.assertEqual(verify_packing(FIXED, [], pack_conflicts(FIXED, [])), (0,0))
        self.assertEqual(verify_packing([], [], pack_conflicts([], [])), (0,0))

    def test_a_greedy_bound_can_remain_open(self):
        targets = [("q","a","b",2,2), ("r","a","b",3,3)]
        proof = pack_conflicts([], targets)
        self.assertEqual(verify_packing([], targets, proof), (0,1))

    def test_integer_enumeration(self):
        # Fix a=0 and bound the other two values, then enumerate the full box.
        hard = [("b","b","a",-1,1),("c","c","a",-1,1)]
        options = [("a","b"),("c","b"),("c","a"),("b","c")]
        for values in product(range(-1,2), repeat=len(options)):
            rows = [(str(k),a,b,v,v) for k,((a,b),v) in enumerate(zip(options,values))]
            oracle = max(sum(d[a]-d[b]==lo for _,a,b,lo,_ in rows)
                         for d in (dict(a=0,b=x,c=y) for x,y in product(range(-1,2), repeat=2)))
            lo,hi = verify_packing(hard, rows, pack_conflicts(hard,rows))
            self.assertLessEqual(lo,oracle)
            self.assertGreaterEqual(hi,oracle)
