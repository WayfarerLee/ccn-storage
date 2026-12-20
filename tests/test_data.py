"""자료의 앞뒤가 맞는지 확인한다."""
import unittest
from collections import defaultdict
import numpy as np
from ccn.data import ALTERNATIVE, DATA, GROUP_NAME, GROUPS, IDS, MATERIALS, OFFICIAL, PAIR_HAZARDS, PAIR_LEVEL, numbers, table
from ccn.graph import base, levels
from ccn.index import blocks


class Data(unittest.TestCase):
    def test_materials(self):
        self.assertEqual(len(IDS), 767)
        self.assertEqual(len(set(IDS)), 767)
        self.assertTrue(all(g and g <= set(GROUP_NAME) for g in GROUPS))
        self.assertEqual(sum(OFFICIAL), 559)
        kept = [r["id"] for r in table(DATA / "candidates.csv") if r["decision"] == "included"]
        self.assertEqual(kept, IDS)

    def test_rules_are_complete(self):
        self.assertEqual(sum(a <= b for a, b in PAIR_LEVEL), 68 * 69 // 2)
        known = {r["hazard"] for r in table(DATA / "hazards.csv")}
        self.assertTrue(set().union(*PAIR_HAZARDS.values()) <= known)

    def test_evidence_of_groups(self):
        """공식 근거의 그룹은 같은 물질의 카드와, 정의 근거의 그룹은 근거 표와 같다."""
        cards, reasons = defaultdict(set), defaultdict(set)
        for r in table(DATA / "same_cas_cards.csv"):
            cards[r["id"], r["cameo_card"]].add(numbers(r["groups"]))
        for r in table(DATA / "definition_evidence.csv"):
            reasons[r["id"]].add(int(r["group"]))
        for r, g, official in zip(MATERIALS, GROUPS, OFFICIAL):
            if official:
                self.assertTrue(r["cameo_cards"], r["id"])
                for c in r["cameo_cards"].split(";"):
                    self.assertIn(g, cards[r["id"], c], r["id"])
            else:
                self.assertEqual(reasons[r["id"]], set(g), r["id"])

    def test_alternatives(self):
        self.assertEqual(len(ALTERNATIVE), 13)
        for r in table(DATA / "alternative_groups.csv"):
            self.assertEqual(numbers(r["groups"]), GROUPS[IDS.index(r["id"])])

    def test_pair_levels_by_definition(self):
        """행렬 곱으로 구한 등급을 정의 그대로(그룹 조합마다) 센 등급과 견준다."""
        m, rng = levels(), np.random.default_rng(1)
        self.assertTrue((m == m.T).all() and (m == base()).all())
        for i, j in rng.integers(0, 767, (4000, 2)):
            if i != j:
                self.assertEqual(m[i, j], max(PAIR_LEVEL[a, b] for a in GROUPS[i] for b in GROUPS[j]))

    def test_all_pairs_counted_once(self):
        b, = blocks([1] * 767)
        self.assertEqual((b.pairs, b.incompatible, b.caution), (293761, 100662, 69169))


if __name__ == "__main__":
    unittest.main()
