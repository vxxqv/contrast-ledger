import unittest
from test_validate import ROOT
from library_profile import profile


class Composition(unittest.TestCase):
    def test_uniform_and_concentrated_arrays(self):
        x = profile([2, 2, 2, 2], 4)
        self.assertEqual(x["lorenz"], [0.0, 0.25, 0.5, 0.75, 1.0])
        self.assertAlmostEqual(x["gini"], 0.0)
        self.assertAlmostEqual(x["shannon_effective_features"], 4)
        y = profile([0, 0, 0, 8], 4)
        self.assertEqual(y["lorenz"], [0.0, 0.0, 0.0, 0.0, 1.0])
        self.assertAlmostEqual(y["gini"], 0.75)
        self.assertEqual((y["shannon_effective_features"], y["nonzero"]), (1.0, 1))

    def test_interpolated_lorenz_and_scale_invariance(self):
        self.assertEqual(profile([1, 3], 4)["lorenz"], [0, 0.125, 0.25, 0.625, 1])
        for rescaled, original in zip(profile([3, 9])["lorenz"], profile([1, 3])["lorenz"], strict=True):
            self.assertAlmostEqual(rescaled, original, places=14)

    def test_invalid_library(self):
        for data in ([], [0, 0], [True, 2], [1.25], [-1, 9]):
            with self.subTest(data=data), self.assertRaises(ValueError):
                profile(data)
