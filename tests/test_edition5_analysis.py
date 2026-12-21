"""Numerical regressions for the public fifth-edition analysis."""
import json
import unittest
from itertools import combinations

import numpy as np

from ccn import edition5_analysis as analysis


class FifthEdition(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads(json.dumps(analysis.collect(), allow_nan=False))

    def test_prediction(self):
        p = self.report["prediction"]
        self.assertEqual((p["records"], p["pairs"], p["reference_I"]), (3027, 914760, 417398))
        for key, tp, fp, precision in (("extended", 238377, 21507, 91.72), ("tuned", 364537, 113305, 76.29)):
            m = p[key]
            self.assertEqual((m["true_positive"], m["false_positive"], m["precision_percent"]), (tp, fp, precision))
            self.assertEqual(tp + m["lower"] + m["unknown"], p["reference_I"])
        self.assertEqual(p["one_endpoint"], {"reference_I": 834796, "found": 635427, "lower": 85371, "unknown": 113998})
        rows = p["extended_minus_base"]
        self.assertEqual([(r["exact_delta"], r["detected_delta"]) for r in rows], [(15, -722), (7, 133), (11, -237)])
        self.assertEqual((rows[0]["joint_pairs"], rows[0]["joint_delta"]), (724117, 770))
        for row in rows:
            self.assertEqual(row["joint_delta"] + row["base_only_delta"] + row["extended_only_delta"],
                             row["detected_delta"])

    def test_cluster_resampling(self):
        b = self.report["prediction"]["bootstrap"]
        self.assertEqual((b["draws"], b["seed"], b["cluster_count"]), (1000, 8, 2572))
        self.assertEqual([round(x, 4) for x in b["product_interval_pp"]], [-0.6522, 0.3563])
        self.assertEqual([round(x, 4) for x in b["single_interval_pp"]], [-0.6526, 0.3565])

    def test_information(self):
        i = self.report["information"]
        self.assertEqual((i["cases"], i["partitions"], i["masks_per_case"], i["masks"]), (25, 86526, 495, 12375))
        self.assertEqual(i["reference_minimum"], 121)
        self.assertEqual([round(x, 3) for x in i["s4_totals"]], [143.323, 131.824, 125.448, 122.004])
        self.assertAlmostEqual(i["random_total"], 126.6666666667)
        self.assertEqual(i["s4_vs_random"], {"better": 20, "equal": 4, "worse": 1})
        self.assertEqual([x["worse"] for x in i["s4_vs_start"]], [202, 19, 0])
        self.assertEqual(i["s4_vs_start"][-1], {"better": 5162, "equal": 7213, "worse": 0})
        self.assertTrue(all(sum(x.values()) == 12375 for x in i["s4_vs_start"]))
        self.assertEqual(i["excess_reduction_percent"], 95.50)
        self.assertEqual([round(i[x], 3) for x in ("gain_mean", "gain_median", "advantage_mean", "advantage_median")],
                         [0.853, 0.695, 0.187, 0.083])

    def test_tied_allocations(self):
        full = self.report["information"]["all_hidden"]
        self.assertEqual((full["s4_total"], full["s6_total"]), (151, 150))
        self.assertEqual((round(full["s4_tie_mean"], 3), round(full["s6_tie_mean"], 3)), (148.727, 151.108))
        self.assertEqual(full["s4_vs_start"]["worse"], 1)
        self.assertEqual(full["case_5_2_observed"][:2], [11, 9])
        self.assertEqual(full["case_5_2_reference"], [9, 11, 11, 8])

    def test_alternatives(self):
        a = self.report["alternatives"]
        self.assertEqual((a["switches"], a["scenarios"], a["pairs"]), (13, 8192, 293761))
        self.assertEqual((a["variable_grade"], a["variable_I"]), (1131, 504))
        self.assertEqual((a["variable_all_codes"], a["variable_direct_I_codes"]), (2983, 1771))
        self.assertEqual((a["base_I_with_extra_codes"], a["base_G_to_I"]), (17829, 14))
        plans = {row["k"]: row for row in a["allocations"]}
        self.assertEqual(set(plans), set(range(1, 50)))
        for k, initial, worst in ((3, 12997, 13265), (5, 4501, 4563), (9, 992, 1050), (10, 714, 776),
                                  (16, 178, 183), (23, 52, 66), (26, 34, 63), (32, 16, 21),
                                  (40, 8, 19), (48, 0, 12)):
            self.assertEqual((plans[k]["base_I"], plans[k]["worst_I"]), (initial, worst))
        for row in plans.values():
            self.assertGreaterEqual(row["worst_direct_I_codes"], row["base_direct_I_codes"])

    def test_directed_splits(self):
        r = self.report["isolation23"]
        self.assertEqual((r["records"], r["directed_splits"]), (8, 254))
        self.assertEqual((r["base"]["feasible_splits"], r["union"]["feasible_splits"]), (32, 2))
        self.assertEqual((r["base"]["minimum_choices"], r["union"]["minimum_choices"]), (1, 1))
        for key, expected in (("moved", [0, 1, 3]), ("base_C", [25, 21, 13]), ("base_I", [3, 0, 0]),
                              ("worst_I", [15, 12, 0]), ("base_direct_I_codes", [12, 0, 0]),
                              ("worst_direct_I_codes", [66, 48, 0]), ("local_zero", [0, 1024, 8192]),
                              ("global_zero", [0, 0, 0])):
            self.assertEqual([r[plan][key] for plan in ("before", "base", "union")], expected)

    def test_true_interaction_not_assumed_additive(self):
        # A shared change may appear only if *both* endpoints switch.
        x, y = np.triu_indices(3, 1)
        flags = np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
        values = np.array([[0, 1, 3], [0, 2, 0], [0, 1, 3], [5, 2, 0]])
        got = analysis._all_totals(values, np.ones(3, bool), np.array([0, 1, -1]), x, y, flags)
        self.assertEqual(got.tolist(), [4, 5, 1, 7])

    def test_hidden_reference_cannot_change_rank(self):
        # Deliberately change every withheld label. Visible labels remain fixed.
        rng = np.random.default_rng(43)
        models = rng.integers(0, 8, (4, 12))
        truth = rng.integers(0, 8, 12)
        level = rng.integers(0, 4, (8, 8))
        known = np.array([[i not in hide for i in range(12)] for hide in combinations(range(12), 4)])
        rank = analysis._rank(known, models, truth, level)
        for i in range(12):
            changed = truth.copy()
            changed[i] = (changed[i] + 1) % 8
            mask = ~known[:, i]
            self.assertTrue(np.array_equal(rank[mask], analysis._rank(known[mask], models, changed, level)))


if __name__ == "__main__":
    unittest.main()
