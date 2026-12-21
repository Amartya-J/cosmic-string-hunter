import unittest

from lensing import splitting_arcsec


class SplittingTests(unittest.TestCase):
    def test_reference(self):
        self.assertAlmostEqual(splitting_arcsec(1e-7, 0.5), 0.2592)

    def test_inclination(self):
        self.assertAlmostEqual(splitting_arcsec(1e-7, 0.5, 30), 0.1296)

    def test_parallel(self):
        self.assertEqual(splitting_arcsec(1e-7, 1, 0), 0)

    def test_invalid_inputs(self):
        for args in [(-1, 1), (1e-7, 2), (1e-7, 1, 100)]:
            with self.assertRaises(ValueError):
                splitting_arcsec(*args)
