"""Check the student benchmark, the coupling axes and the conversion to fb."""
import unittest

from CrossSectionFit.differential_fit import DifferentialFit
from CrossSectionFit.plot_couplings import scan_couplings


class FitContourTests(unittest.TestCase):
    def test_benchmark_and_lower_edge(self):
        fit = DifferentialFit.load()
        rates = scan_couplings(fit, 350, 1.925, 0.1, [0, 40, 56], [0, 100])
        self.assertEqual(rates.shape, (2, 3))
        self.assertAlmostEqual(rates[1, 1], 0.0895233, places=7)
        self.assertAlmostEqual(rates[0, 2], 1000 * fit.total.sigma_pb(350, 1.925, 0.1, 56, 0))
        self.assertLess(rates[0, 2], rates[0, 0])
