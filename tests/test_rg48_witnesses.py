"""Table 4.8의 제5판 회피 사건과 후속 증인을 구분하여 검사한다."""
import unittest

from ccn import rg48_witnesses as rg
from ccn.data import minimum


def original(k, side):
    names = {}
    groups = ";".join(str(names.setdefault(x, len(names) + 1)) for x in minimum(k))
    row = {"id": "X0001" if side == "before" else "X0002", "k": k, "groups": groups, "before": "", "after": ""}
    row[side] = "8:70"
    return row


class Witnesses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.main = rg.check()
        cls.extra = rg.check_extra()

    def test_two_collections(self):
        self.assertEqual((len(self.main), len(self.extra)), (836, 14))
        self.assertTrue(self.main.keys().isdisjoint(self.extra))
        for cases, prefix, ties in ((self.main, "W", 297), (self.extra, "X", 10)):
            self.assertEqual(sum(v["before"] == v["after"] for v in cases.values()), ties)
            for (k, a, b), r in cases.items():
                self.assertTrue(2 <= k <= 49 and a <= b)
                self.assertLessEqual(r["before"], r["after"])
                self.assertTrue(r["before_id"].startswith(prefix) and r["after_id"].startswith(prefix))

    def test_recovered(self):
        for key, expected in {(27, 8, 70): (1, 1), (11, 7, 37): (1, 4), (10, 1, 44): (5, 5),
                              (7, 30, 44): (60, 76), (4, 5, 38): (0, 0)}.items():
            self.assertEqual((self.main[key]["before"], self.main[key]["after"]), expected)

    def test_followup(self):
        self.assertEqual({k: (r["before"], r["after"]) for k, r in self.extra.items()}, {
            (11, 39, 76): (4, 4), (11, 59, 76): (6, 6),
            (12, 2, 44): (0, 0), (12, 35, 44): (0, 0), (12, 35, 59): (0, 0), (12, 40, 59): (3, 13),
            (14, 35, 38): (0, 0), (14, 35, 44): (0, 0), (14, 35, 59): (0, 0), (14, 50, 76): (1, 2),
            (15, 38, 39): (14, 16), (15, 38, 59): (7, 16), (15, 44, 45): (0, 0), (15, 45, 59): (0, 0)})

    def test_cost_alone_is_not_enough(self):
        with self.assertRaisesRegex(ValueError, "증인에서 감소"):
            rg._verify([original(27, "before"), original(26, "after")], "X", 1)

    def test_wrong_cost(self):
        row = original(27, "before")
        row["groups"] = ";".join(map(str, list(range(1, 28)) + [1] * 740))
        with self.assertRaisesRegex(ValueError, "비적합 쌍 총수"):
            rg._verify([row], "X", 1)

    def test_missing_side_and_duplicate(self):
        row = original(27, "before")
        with self.assertRaisesRegex(ValueError, "짝을 이루는"):
            rg._verify([row], "X", 1)
        row["before"] = "8:70;8:70"
        with self.assertRaisesRegex(ValueError, "중복"):
            rg._verify([row], "X", 1)
