"""Independent quadrature, cancellation regression, phase and sign checks."""

import unittest

import numpy as np
from enclose import coefficients, damping, propagate
from flint import arb, ctx


class Checks(unittest.TestCase):
    def test_independent_grid(self):
        n = 512
        x = np.arange(n) * 2 * np.pi / n
        c = np.cos(x)
        a = np.minimum(1, np.exp((c[None, :] - c[:, None]) / (4 * np.pi)))
        for delay in range(2):
            d = np.sin(x) * delay * 3 * np.pi / 16
            val = a * (
                np.exp(1j * (x[None, :] + d[:, None] - d[None, :]))
                - np.exp(1j * x[:, None])
            )
            exact = np.fft.fft(val.mean(1)) * np.exp(-delay * 3 * np.pi**2 / 16) / n
            for (i, _), z in coefficients(n, delay).items():
                self.assertLess(abs(exact[i] - float(z.mid())), 1e-11)

    def test_cancellation_and_invalid(self):
        self.assertTrue(damping(-3, 12, 8) == 1)
        with self.assertRaises(ArithmeticError):
            propagate({(0, 0): arb("nan")}, 2)
        with self.assertRaises(ValueError):
            coefficients(259, 0)

    def test_signs(self):
        with ctx.workprec(144):
            for d, (lo, hi) in enumerate(
                [("0.03633549", "0.03634216"), ("-0.00045650", "-0.00045620")]
            ):
                c = coefficients(8192, d)
                self.assertTrue(propagate(c, 0)[0].contains(0))
                self.assertTrue(propagate(c, 1)[0].contains(0))
                r, _ = propagate(c, 19)
                self.assertTrue(arb(lo) < r < arb(hi))


if __name__ == "__main__":
    unittest.main()
