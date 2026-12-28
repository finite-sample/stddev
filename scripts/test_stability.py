"""Small checks for ANES wave selection, recoding and analytic samples."""

import importlib
import unittest

import numpy as np
import pandas as pd
from ideology_steps import comparisons

cross = importlib.import_module("09_crossitem")
facets = importlib.import_module("12_facets")


class StabilityTest(unittest.TestCase):
    def test_order(self):
        columns = cross.ITEMS["Iraq troops"][0]
        frame = pd.DataFrame([[1, 3, 2, -8, 4]], columns=columns)
        np.testing.assert_allclose(
            cross.responses(frame, "Iraq troops"),
            [[1, 2, 3, np.nan, np.nan]],
        )

    def test_pair_exclusion(self):
        x = pd.Series(range(50))
        frame = pd.DataFrame({"ideology": x, "party id": x, "health care": -x})
        raw, adjusted, _ = cross.paired_mean(frame, [(x, x)] * 3)
        self.assertAlmostEqual(raw, -1)
        self.assertAlmostEqual(adjusted, -1)

    def test_missing_data(self):
        frame = pd.DataFrame({"school": range(100)})
        y = frame.school.where(frame.school > 10)
        r2, n = facets.fit(y, frame)
        self.assertEqual(n, 89)
        self.assertAlmostEqual(r2, 1)

    def test_heldout_waves(self):
        rng = np.random.default_rng(47)
        frame = pd.DataFrame(
            rng.integers(1, 8, (80, 5)),
            columns=[f"DER09W{w}" for w in [1, 2, 6, 10, 11]],
        )
        frame["DER09W10"] = frame.DER09W2
        frame.loc[:9, "DER09W1"] = -6
        table = comparisons(frame)
        groups = table.groupby(["wave_from", "wave_to"])
        self.assertEqual(set(groups.groups), {(1, 2), (2, 10), (10, 11)})
        self.assertTrue(groups.N.sum().eq(70).all())
        self.assertTrue(groups.get_group((2, 10)).same.eq(1).all())


if __name__ == "__main__":
    unittest.main()
