"""공개된 두 배치 대조와 하한의 오류 감지."""
import json
import unittest
from unittest.mock import patch

from ccn import review_evidence as review


class ReviewEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads(json.dumps(review.collect(), ensure_ascii=False))

    def test_warning_totals(self):
        w = self.report["warnings7"]
        self.assertEqual(w["codes"], ["G", "R3", "E", "R1", "F", "T", "R4"])
        self.assertEqual(w["base"], {"I": 16, "counts": [14, 13, 12, 14, 10, 12, 3], "total": 78})
        self.assertEqual(w["warnings7_K32"], {"I": 16, "counts": [13, 10, 9, 8, 4, 7, 3], "total": 54})
        self.assertEqual((w["sum_of_minima"], w["joint_lower"]), (48, 54))

    def test_isolation(self):
        rows = self.report["isolation"]["rows"]
        self.assertEqual([r["k"] for r in rows], list(range(22, 27)))
        self.assertEqual([r["initial_I"] for r in rows], [62, 52, 46, 40, 34])
        self.assertEqual([r["I48"] for r in rows], [66, 56, 48, 42, 36])
        self.assertEqual([r["delta"] for r in rows], [4, 4, 2, 2, 2])
        self.assertEqual([r["union_base"] for r in rows], [50, 50, 51, 51, 51])
        for r in rows:
            self.assertEqual(r["initial_lower"], r["initial_I"])
            self.assertEqual(r["lower48"], r["I48"])
            self.assertEqual((r["base_compartments"], r["plan48_compartments"], r["union_plan48"]), (49, 48, 52))

    def test_valid_pair_count_but_wrong_warnings(self):
        # 같은 16쌍이라도 일곱 경고의 최솟값을 달성하지 않으면 실패해야 한다.
        with patch.object(review, "allocation", return_value=review.minimum(32)):
            with self.assertRaisesRegex(ValueError, "경고 합계"):
                review._warnings()

    def test_wrong_bound(self):
        with patch.object(review.conflict, "lower", return_value=65):
            with self.assertRaisesRegex(ValueError, "22군의 하한"):
                review._isolation()
