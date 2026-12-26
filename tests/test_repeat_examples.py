from fractions import Fraction
from unittest import TestCase

from rattle_evolve.repeat import evaluate


class RepeatExamples(TestCase):
    def test_selecting_the_middle_pilot_can_increase_error(self):
        triples = [(-1, 0, 1), (7, 7, 7)]
        scores = [(0, 2, 0), (1, 1, 1)]
        result = evaluate(triples, scores, 1)
        self.assertEqual(result.baseline, 1)
        self.assertEqual(result.between, Fraction(1, 12))
        self.assertEqual(result.loss, Fraction(29, 24))
        self.assertEqual(result.within, Fraction(-7, 24))

    def test_every_item_purchased(self):
        values = [(1, 2, Fraction(1, 11)), (3.1, 0, -1)]
        report = evaluate(values, values, 2)
        self.assertEqual(report.loss, report.baseline * Fraction(3, 4))
        self.assertEqual(report.within, 0)
