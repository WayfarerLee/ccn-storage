"""Regression and failure tests for the published numeric search logs."""
import json
import unittest

from ccn import edition5_search as audit


class SearchLogs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads(json.dumps(audit.collect(), allow_nan=False))

    def test_numeric_columns_only(self):
        for path, fields, count in (("data/search_audit.csv", audit.AUDIT, 1175),
                                    ("data/search_trials.csv", audit.TRIAL, 2486)):
            rows = audit._read(path)
            self.assertEqual(len(rows), count)
            self.assertEqual(list(rows[0]), fields)
            for row in rows:
                for name, value in row.items():
                    self.assertRegex(value, r"^-?\d+(\.\d+)?$" if name in ("T0", "Tmin") else r"^-?\d+$")

    def test_main_counters(self):
        a = self.report["annealing"]
        self.assertEqual((a["k_count"], a["runs"], a["stage_counts"]), (47, 1175, [470, 470, 235]))
        self.assertEqual((a["attempts"], a["main_proposals"], a["valid_proposals"]),
                         (2350000000, 2349960587, 2150156187))
        self.assertEqual((a["perturb_attempts"], a["perturb_valid"], a["perturb_accepted"]),
                         (39413, 33759, 4570))
        self.assertEqual(a["perturbation_histogram"], [23, 5, 9, 5, 1133])
        self.assertEqual((a["four_moves"], a["fewer_than_four"], a["no_move"]), (1133, 42, 23))
        self.assertEqual((a["uphill_tested"], a["uphill_accepted"]), (2094789096, 9761668))
        self.assertAlmostEqual(a["uphill_acceptance_percent"], 0.4659976519)
        self.assertEqual(a["scope"], "numeric_logs_and_conditional_probabilities")

    def test_temperature_schedule_and_probabilities(self):
        rows = self.report["annealing"]["temperature_rows"]
        self.assertEqual([r["T0"] for r in rows], [0.01, 0.1, 0.35, 1.0])
        self.assertEqual([r["runs_per_k"] for r in rows], [16, 5, 3, 1])
        self.assertEqual([r["runs"] for r in rows], [752, 235, 141, 47])
        self.assertEqual([r["uphill_accepted"] for r in rows], [13331, 1834583, 4529274, 3384480])
        p = [r["theory_percent"] for r in rows]
        self.assertEqual([round(r["I_plus_1_unit_scale"], d) for r, d in zip(p, (1, 3, 1, 1))],
                         [0, 0.005, 5.7, 36.8])
        self.assertGreater(p[0]["I_plus_1_unit_scale"], 0)  # rounded display only
        self.assertEqual([round(r["mean_plus_0_01"], 1) for r in p], [0.7, 60.7, 86.7, 95.1])
        self.assertEqual([round(r["mean_plus_0_10"], 1) for r in p], [0, 0.7, 24.0, 60.7])
        self.assertAlmostEqual(p[0]["I_plus_1_at_K2_reference"], 0.000040077847467, places=12)

    def test_independent_starts(self):
        r = self.report["independent"]
        self.assertEqual((r["k_count"], r["sa_hits"], r["ts_hits"], r["union_hits"], r["common_hits"]),
                         (43, 20, 6, 22, 4))
        self.assertEqual(r["ts_extra"], [29, 38])
        self.assertEqual((r["SA"]["total_gap"], r["TS"]["total_gap"], r["best_of_two_gap"]), (39, 660, 36))
        self.assertEqual((r["SA"]["steps"], r["TS"]["steps"]), (304105921, 1419000))
        self.assertEqual(r["scope"], "independent_start_logs")

    def test_comparison(self):
        b = self.report["comparison"]
        self.assertEqual((b["runs"], b["starts"], b["classes"]), (2400, 240, 172))
        self.assertEqual(b["k"], [3, 4, 5, 6, 7, 8, 9, 48])
        self.assertEqual(b["hits_by_k"], [102, 24, 6, 25, 5, 0, 0, 0])
        rows = b["rows"]
        self.assertEqual(len(rows), 10)
        self.assertEqual([r["runs"] for r in rows], [240] * 10)
        self.assertEqual([(r["hits"], r["median_gap"]) for r in rows],
                         [(14, 69), (15, 67), (17, 70), (14, 43), (12, 110),
                          (15, 92), (20, 57), (34, 27), (10, 124), (11, 116)])
        self.assertEqual([r["total_proposals"] for r in rows[::2]], [65536 * 240] * 5)
        self.assertEqual([r["total_proposals"] for r in rows[1::2]],
                         [29028665, 31695313, 34982455, 33714813, 34520345])
        self.assertEqual(b["scope"], "start_scores_and_final_assignments")

    def test_corrupted_numeric_log(self):
        rows = audit._numeric("data/search_audit.csv", audit.AUDIT)
        lower = {k: 0 for k in range(2, 49)}
        for key, value, reason in (("seed", rows[1]["seed"], "repeated"),
                                   ("Tmin", 0, "Temperature"), ("main_proposals", 2000000, "budget"),
                                   ("uphill_accepted", -1, "main proposal"), ("perturb_accepted", 5, "perturbation")):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, reason):
                audit._annealing([dict(rows[0], **{key: value}), *rows[1:]], lower)
        with self.assertRaisesRegex(ValueError, "Missing stage"):
            audit._annealing(rows[1:], lower)


if __name__ == "__main__":
    unittest.main()
