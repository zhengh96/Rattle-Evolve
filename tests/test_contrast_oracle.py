from fractions import Fraction as F
import unittest

from rattle_evolve.contrast import bound


class TestContrastOracle(unittest.TestCase):
    def test_complementary_rows(self):
        # Two logistic probabilities sum to one iff their logits are opposite.
        # The root contrast is the mean of the row contrasts. Shifting the
        # columns in opposite directions attains the extra 2*error exactly.
        for delta in (F(1, 128), F(1, 2**80)):
            error = delta / 8
            rows = [(0, 1 + delta), (0, -1 + delta)]
            radius = bound([1, 1], [0, 0], rows, error=error).radius
            self.assertIsInstance(radius, F)
            self.assertGreaterEqual(radius, delta + 2 * error)

    def test_unequal_counts(self):
        # With y = exp(f_2 - f_1), the first column sum gives
        # 2*y**2 - y - exp(3*d) = 0. At z = exp(d) this polynomial
        # equals -z*(z-1)**2 < 0, so the unique positive root exceeds z.
        d = F(1, 32)
        rows = [(0, 0), (0, 0), (0, 3 * d)]
        radius = bound([1, 2], [0, 0], rows).radius
        self.assertIsInstance(radius, F)
        self.assertGreater(radius, d)

    def test_three_state_amplification(self):
        # Take two copies each of A=(-e,e,2+e), B=(2-e,-e,e), allowed
        # perturbations of the rows below. Write t=Z_A/Z_B for the ratio
        # of row normalizers, a=exp(e), H=exp(2). The column constraints
        # and the sum of row A give the strictly decreasing equation
        #   1/(1+t/H) + 2/(1+t*a**2) + 1/(1+t*H) = 2.
        # At t=1/a, LHS-2 = -a*(a-1)*(H-1)**2/((a+1)*(a*H+1)*(a+H)).
        # Hence t<1/a. The same column constraints give
        #   exp(f_3-f_1) = a**2*(H+t)/(1+H*t)
        #                > a**2*(a*H+1)/(H+a) > a**(5/2),
        # since H > 5 > sqrt(a)+1+1/sqrt(a) for this e.
        e = F(1, 512)
        rows = [(0, 0, 2), (2, 0, 0)] * 2
        # Approximate the unperturbed middle value log((1+exp(-2))/2).
        # The candidate endpoint contrast is exactly zero.
        candidate = [0, F(-145, 256), 0]
        # Require a tight enough nominal certificate to expose a rule
        # that simply adds 2*e to the unperturbed radius.
        self.assertLess(bound([1, 2, 1], candidate, rows).radius, e / 2)
        radius = bound([1, 2, 1], candidate, rows, error=e).radius
        self.assertIsInstance(radius, F)
        self.assertGreater(radius, 5 * e / 2)
