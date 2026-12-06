"""Composition merging must conserve each isotope, not just normalize fractions."""
import unittest

import numpy as np

from prepare_ccsn_saha_merged import mass_weighted_fractions


class CompositionMergeTests(unittest.TestCase):
    def test_isotope_conservation_with_nonuniform_density(self):
        source = {"h1": np.array([0.9, 0.1, 0.5]), "he4": np.array([0.1, 0.9, 0.5])}
        masses = np.array([1., 9., 2.])
        result = mass_weighted_fractions(source, ["h1", "he4"], masses, [(0, 2), (2, 3)])
        np.testing.assert_allclose(result[0], [0.18, 0.82])
        np.testing.assert_array_equal(result[1], [0.5, 0.5])
        np.testing.assert_allclose(np.array([10., 2.]) @ result,
                                   [masses @ source["h1"], masses @ source["he4"]])

    def test_missing_isotope_does_not_get_renormalized(self):
        with self.assertRaises(ValueError):
            mass_weighted_fractions({"h1": np.array([0.7])}, ["h1"], np.ones(1), [(0, 1)])


if __name__ == "__main__":
    unittest.main()
