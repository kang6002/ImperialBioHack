import unittest

import numpy as np
import pandas as pd

from compare import conditions
from directional import DEFAULT_GROUPS, directed_pairs, make_features


class LayerTests(unittest.TestCase):
    def test_role_and_orientation_required(self):
        edges = pd.DataFrame({"source": ["a", "b", "a", "a"], "target": ["b", "a", "b", "x"],
                              "source_genesymbol": ["A", "B", "A", "A"], "target_genesymbol": ["B", "A", "B", "X"],
                              "is_directed": [True, True, False, False]})
        roles = pd.DataFrame({"source": ["composite"] * 3, "entity_type": ["protein"] * 3,
                              "category": ["ligand", "receptor", "receptor"], "uniprot": ["a", "b", "x"]})
        mapping = {"A": "S", "B": "R", "X": "X"}
        self.assertEqual(directed_pairs(edges, roles, mapping, list(mapping.values())).values.tolist(), [["S", "R"]])

    def test_joint_support_not_independent_maxima(self):
        idx = pd.Index(list("ABCDEF"))
        pairs = pd.DataFrame({"ligand": list("ACAEB"), "receptor": list("BDBFC")})
        de = pd.DataFrame({"z_fib_ivh": [0, 2, 0, 0, 0, 0], "tested_fib": 1,
                           "z_mac_hi_ivh": [4, 0, 0, 0, 9, 0], "tested_mac_hi": [1, 1, 1, 1, 0, 1]}, index=idx)
        ex = pd.DataFrame({"fibro_logcpm": [0, 1.5, 0, 3, 0, 2], "macro_logcpm": 0.0,
                           "mono_logcpm": [0, 0, 2, 0, 0, 0]}, index=idx)
        F = make_features(idx, pairs, de, ex, DEFAULT_GROUPS, 1.96, 10)
        self.assertEqual(F.loc["A", "a3x_myeloid_to_fib_ligand"], 6)
        self.assertEqual(F.loc["B", "a3x_myeloid_to_fib_receptor"], 6)
        self.assertEqual(F.loc["B", "a3x_fib_to_myeloid_ligand"], 4)
        self.assertEqual(F.loc["C", "a3x_fib_to_myeloid_receptor"], 4)
        self.assertEqual(F.loc[["D", "E", "F"]].to_numpy().sum(), 0)
        ex.loc["B", "fibro_logcpm"] = np.log10(1 + 9)
        F2 = make_features(idx, pairs, de, ex, DEFAULT_GROUPS, 1.96, 10)
        self.assertEqual(F2.loc["A", "a3x_myeloid_to_fib_ligand"], 0)

    def test_two_scores_remain_separate_and_unknown_is_neutral(self):
        b = pd.DataFrame({"seed_0": [1, 2, 3]}, index=list("abc"))
        p = pd.DataFrame({"seed_0": [3, 1, 100]}, index=b.index)
        covered = pd.Series([True, True, False], index=b.index)
        arms, proxy = conditions(b, b.copy(), p, covered)
        np.testing.assert_allclose(proxy.seed_0, [1, .5, .5])
        np.testing.assert_allclose(arms["A1x"].seed_0, [(1/3+1)/2, (2/3+.5)/2, .75])
        pd.testing.assert_frame_equal(arms["A1x"], arms["A3x+A1x"])
        pd.testing.assert_frame_equal(arms["current"], b)
        with self.assertRaisesRegex(ValueError, "same genes and seeds"):
            conditions(b, b.iloc[::-1], p, covered)


if __name__ == "__main__":
    unittest.main()
