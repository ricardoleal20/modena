import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from b08_ideal_volume import ideal_volume_reference


class IdealVolumeReference(unittest.TestCase):
    def test_gamma_law_counts_molecules_and_volume_measure(self):
        reference = ideal_volume_reference(4, 2.0, 0.0, [-1.0, 0.0, 0.5])
        self.assertEqual(reference["mean"], 2.5)
        self.assertEqual(reference["variance"], 1.25)
        self.assertEqual(reference["cdf"][:2], [0.0, 0.0])
        self.assertAlmostEqual(reference["cdf"][2], 1.0 - 65.0 / (24.0 * math.e), places=14)

    def test_positive_cutoff_matches_conditional_shape_two(self):
        reference = ideal_volume_reference(1, 2.0, 1.0, [1.0, 2.0, 3.0])
        self.assertAlmostEqual(reference["mean"], 5.0 / 3.0)
        self.assertAlmostEqual(reference["variance"], 7.0 / 18.0)
        self.assertEqual(reference["cdf"][0], 0.0)
        self.assertAlmostEqual(reference["cdf"][1], 1.0 - 5.0 / 3.0 * math.exp(-2.0))
        self.assertAlmostEqual(reference["cdf"][2], 1.0 - 7.0 / 3.0 * math.exp(-4.0))

    def test_far_tail_does_not_disappear_under_absolute_underflow(self):
        reference = ideal_volume_reference(1, 1.0, 1e8, [1e8, 1e8 + 1.0])
        self.assertAlmostEqual(reference["variance"], 1.0, places=6)
        self.assertAlmostEqual(reference["cdf"][1], -math.expm1(-1.0), places=7)

    def test_invalid_distribution_parameters_are_rejected(self):
        for molecules, rate, lower in [(0, 1.0, 0.0), (1, 0.0, 0.0), (2, 1.0, -1.0)]:
            with self.subTest(molecules=molecules, rate=rate, lower=lower):
                with self.assertRaises(ValueError):
                    ideal_volume_reference(molecules, rate, lower, [1.0])
        with self.assertRaises(ValueError):
            ideal_volume_reference(4, 1.0, 0.0, [math.nan])
