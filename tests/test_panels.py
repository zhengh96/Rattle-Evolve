from fractions import Fraction as F
import unittest
from rattle_evolve.panels import Guaranteed, options, reply


class Check(unittest.TestCase):
    def setUp(self):
        self.cycle = [(i, (i + 1) % 4, 1, 2) for i in range(4)]
        self.singles = [(1, (i,)) for i in range(4)]

    def test_readings_and_panels(self):
        e, p = self.cycle, self.singles
        self.assertEqual(options(4, e, p, {}, 3), (3, "buy", (0, 1, 2, 3)))
        self.assertEqual(options(4, e, p, {0: 0}, 2), (2, "buy", (2,)))
        self.assertEqual(options(4, e, p, {0: 0, 2: 2}, 1), (1, "buy", (3,)))
        self.assertEqual(options(4, e, p, {0: 0, 1: 1, 2: 2}, 1), (1, "buy", (3,)))
        self.assertEqual(options(4, e, p, {0: 0, 1: 0, 2: 3}, 0), (0, "edge", (0, 1)))
        p = [(2, (0, 1)), (2, (2, 3)), (3, (0, 1, 2, 3))]
        self.assertEqual(options(4, e, p, {}, 4), (3, "buy", (2,)))
        self.assertIsNone(options(4, e, p[:1], {}, 8))
        self.assertIsNone(options(4, e, p, {}, 2))

    def test_defense(self):
        e, p = self.cycle, self.singles + [(2, (0, 1)), (2, (1, 3))]
        for i, (price, _) in enumerate(p):
            z = reply(4, e, p, {}, 2, i)
            self.assertEqual(set(z), set(p[i][1]))
            self.assertIsNone(options(4, e, p, z, 2 - price))
        z = reply(4, e, p, {0: 5}, 2, 1)
        self.assertIsNone(options(4, e, p, z, 1))
        self.assertEqual(z[0], 5)
        with self.assertRaises(Guaranteed):
            reply(4, e, p, {0: 5}, 2, 2)
        with self.assertRaises(ValueError) as err:
            reply(4, e, p, {}, 0, 0)
        self.assertNotIsInstance(err.exception, Guaranteed)

    def test_panel_cannot_see_a_separate_cycle(self):
        p = [(1, (0, 1)), (1, (2, 3))]
        self.assertIsNone(options(4, self.cycle, p, {}, 1))
        self.assertEqual(options(4, self.cycle, p, {}, 2), (2, "buy", (0, 1)))
        with self.assertRaises(Guaranteed):
            reply(4, self.cycle, p, {}, 2, 0)

    def test_boundary(self):
        p = [(2, (0, 1))]
        e = [(0, 1, 0, F(1, 3)), (1, 0, -1, -F(1, 3))]
        self.assertIsNone(options(2, e, p, {}, 5))
        self.assertEqual(reply(2, e, p, {0: 1}, 2, 0)[1], F(4, 3))
        e[1] = (1, 0, -1, -F(1, 3) - F(1, 10**30))
        self.assertEqual(options(2, e, p, {}, 2), (2, "buy", (0,)))
        self.assertIsNone(options(2, e, [], {}, 5))

    def test_contract(self):
        for e in ([(0, 1, 0, 1.0)], [(0, 0, 0, 0)], [(1, 2, 2, 1)]):
            with self.assertRaises(ValueError):
                options(3, e, [], {}, 1)
        for p in ([(0, (1,))], [(2, (0, 0))], [(1, ())], [(1, (True,))]):
            with self.assertRaises(ValueError):
                options(2, [], p, {}, 2)

    def test_large_steps_and_ties(self):
        k = 10**12 + 39
        p = [(k, (0,)), (k + 1, (2,)), (k + 2, (1,)), (k + 2, (3,)), (k, (0,))]
        self.assertEqual(
            options(4, self.cycle, p, {}, 3 * k + 3), (3 * k + 3, "buy", (0, 1, 4))
        )
        for i in range(5):
            z = reply(4, self.cycle, p, {}, 3 * k + 2, i)
            self.assertIsNone(options(4, self.cycle, p, z, 3 * k + 2 - p[i][0]))

    def test_package_changes_first_move(self):
        e = self.cycle + [(1, 4, 1, 2), (4, 0, 1, 2)]
        p = [(2, (i,)) for i in range(5)] + [(3, (0, 2))]
        self.assertEqual(options(5, e, p, {}, 5), (5, "buy", (5,)))

    def test_free_group_is_not_a_defense_after_expensive_purchase(self):
        p = [(3, (0,)), (1, (1,)), (1, (2,)), (1, (3,))]
        z = reply(4, self.cycle, p, {}, 4, 0)
        self.assertEqual(set(z), {0})
        self.assertIsNone(options(4, self.cycle, p, z, 1))
