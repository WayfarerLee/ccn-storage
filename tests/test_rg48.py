"""Cross-check public Table 4.8 proof machinery on tiny instances and the event ledger."""
import unittest
from itertools import product
from unittest.mock import patch

import numpy as np

from ccn import rg48
from ccn.rg48_covers import covers, seats


class Covers(unittest.TestCase):
    def test_disjoint_cover_and_total_gap(self):
        sets = {frozenset(s): c for s,c in [((0,1),2), ((1,2),1), ((0,),1), ((2,),1), ((0,1,2),0), ((),3)]}
        self.assertEqual(list(covers([0,1,2],sets,2,1)), [])
        self.assertEqual(len(list(covers([0,1,2],sets,2,2))), 1)
        self.assertEqual(len(list(covers([0,1,2],sets,2,3))), 3)
        self.assertEqual(len(list(covers([0,1,2],sets,3,4))), 0)

    def test_supported_seats_never_pruned(self):
        rng = np.random.default_rng(81)
        for _ in range(20):
            c = rng.integers(0,6,size=(5,3))
            allowed = rng.random((5,3)) < .73
            solutions = []
            for groups in product(range(3), repeat=5):
                if all(allowed[i,g] for i,g in enumerate(groups)):
                    total = sum(c[i,g]+groups[:i].count(g) for i,g in enumerate(groups))
                    solutions.append((total, groups))
            for budget in range(3,17):
                result = seats(c,allowed,budget)
                legal = [g for v,g in solutions if v<=budget]
                if not legal:
                    self.assertIsNone(result)
                    continue
                self.assertIsNotNone(result)
                self.assertFalse((result & ~allowed).any())
                for groups in legal:
                    self.assertTrue(all(result[i,g] for i,g in enumerate(groups)))

    def test_bad_matcher_fails_closed(self):
        with patch("ccn.rg48_covers.linear_sum_assignment", return_value=(np.arange(2), np.array([0,1]))):
            with self.assertRaisesRegex(ValueError,"invalid matching"):
                seats(np.array([[3,0],[3,0]]),np.ones((2,2),bool),3)


class Ledger(unittest.TestCase):
    def test_false_or_missing_event_is_rejected(self):
        key = (11,1,44)
        fake = dict(k=11,a=1,b=44,base_before=1,base_after=0,old="U",v5="W")
        with self.assertRaisesRegex(ValueError,"classification"):
            rg48.reconcile([fake],{key:(1,0)},{},{},{})
        with self.assertRaisesRegex(ValueError,"missing"):
            rg48.reconcile([],{key:(1,0)},{},{},{})
        with self.assertRaisesRegex(ValueError,"conflicting"):
            rg48.reconcile([],{key:(1,0)},{key:1},{key:1},{})

    def test_proof_type_per_event(self):
        rows = rg48.audit()
        self.assertEqual(len({r["event_id"] for r in rows}),1300)
        for r in rows:
            self.assertGreater(r["base_before"],r["base_after"])
            if r["v5"] == "F":
                self.assertGreater(r["lower"],r["upper"])
            elif r["followup"] == "W":
                self.assertLessEqual(r["before"],r["after"])
                self.assertTrue(r["before_id"] and r["after_id"])
            else:
                self.assertEqual(r["method"],"open")
