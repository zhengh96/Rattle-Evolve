"""Check the standalone examples with non-native Fraction components."""
from fractions import Fraction as F
import unittest

from moment_witness.witness import two_laws
from move_quota.quota import envelope
from pair_risk.pair_risk import audit
from paired_stop.gate import witness
from reference_check.compare import Pair, compare
from shared_launches.launches import budget, pair_risk, risk
from reuse.reuse import select, retry
from matching.matching import audit as audit_matching
from completion.completion import audit as audit_completion
from split_audit.split import estimate, risks


class Component(int):
    """Trap unsafe multiplication, including cross-products in comparisons."""

    def __mul__(self, other):
        raise OverflowError("arithmetic on a caller's integer component")

    __rmul__ = __mul__


class Source(int):
    # Fraction reduces the components with // after combining their ratios.
    @property
    def numerator(self):
        return self

    def __mul__(self, other):
        return Source(int(self) * other)

    def __floordiv__(self, other):
        return Component(int(self) // other)


def supplied(n, d=1):
    return F(Source(n), Source(d))


class ExactInputs(unittest.TestCase):
    def test_completion(self):
        result = audit_completion([supplied(1, 2),0,1], {0:supplied(1, 3)},
                                  1, 2, domain="unit")
        self.assertEqual(result.decision, "open")
        self.assertEqual(result.best[0], F(1,3))
        self.assertEqual(result.adverse[0], F(1,3))

    def test_matching(self):
        big = supplied(2**64)
        out = audit_matching([big]*3, [[supplied(1)]*3]*3)
        self.assertEqual(out, ((2**64 - 1)**2,)*4)

    def test_prepaid(self):
        huge = supplied(2**64)
        self.assertEqual(select([huge, huge]), (F(1, 2), F(1, 2)))
        self.assertEqual(retry(huge, [huge]), 1 - F(1, 2**64))

    def test_weighted_ranking(self):
        row = Pair("large", 0, 2**32, 0, 0, supplied(2**32))
        self.assertEqual(compare([row]).high, -(2**32))

    def test_checked_reference(self):
        row = Pair("a", 0, 1, 0, 1)
        result = compare([row], {"a": supplied(1, 2**32)})
        self.assertEqual(result.high, F(1, 2**31) - 1)

    def test_split(self):
        y = [supplied(1, 2), 1, 0, 2]
        def constant(i, j, a, b):
            return [supplied(2, 3)]*4
        self.assertEqual(estimate(4, dict(enumerate(y)), constant), F(7, 8))
        self.assertEqual(risks(y, constant)[3], F(35, 576))

    def test_laws(self):
        p = [supplied(1, 4), supplied(3, 4)]
        result = two_laws(p, [F(1, 2)]*2, [3, 1], [True, False])
        self.assertEqual(result.ratio, F(5, 3))

    def test_quota(self):
        self.assertEqual(envelope(1, 0, supplied(1, 4), 0), (0, 0))

    def test_weights(self):
        result = audit(4, [supplied(1), 0, 0, 0, 0, 1], F(5, 4), 8)
        self.assertEqual(result.safe_share, F(1, 8))

    def test_cap(self):
        result = audit(4, [1, 0, 0, 0, 0, 1], supplied(5, 4), 8)
        self.assertEqual(result.safe_share, F(1, 8))

    def test_paired_stop(self):
        result = witness([(5, -5), (20, -20)], n=4, rt=1.0,
                         mean=supplied(1, 100), kish=2, delete_one=True)
        self.assertEqual(result, 0)

    def test_launches(self):
        with self.subTest(function="pair_risk"):
            self.assertEqual(pair_risk(2, 1, supplied(3, 4)), F(1, 2))
        with self.subTest(function="risk"):
            self.assertEqual(risk(1, 3, supplied(3, 4)), F(27, 64))
        with self.subTest(function="budget"):
            self.assertEqual(budget(1, F(3, 4), supplied(9, 20)), 3)


if __name__ == "__main__":
    unittest.main()
