"""Regression and negative checks for supplementary certificates on both CI platforms."""
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch
import csv
import copy
import json
import subprocess
import sys
import tempfile

from ccn import followup
from ccn.data import ROOT
from ccn.rg48 import audit
from followup.isolation import verify_prices
from followup.isolation.independent import witness_costs

HERE = ROOT / "followup"


class Followup(TestCase):
    def test_limits_and_attainability(self):
        rows = followup.isolation_rows()
        self.assertEqual([r["k"] for r in rows if r["lower"] < r["upper"]], [12, 13, 14])
        self.assertEqual([r["lower"] for r in rows], [452,366,296,242,195,162,135,111,92,77])
        self.assertEqual([r["upper"] for r in rows[:3]], [469,374,302])

    def test_event_evidence(self):
        rows = followup.event_rows()
        self.assertEqual(sum(r["followup"] == "U" for r in rows), 4)
        self.assertEqual(sum(r["v5"] == "U" for r in rows), 18)
        self.assertEqual({r["event_id"]: (r["before_min"], r["after_max"], r["latest"])
                          for r in rows if r["followup"] == "U"},
                         {"K18-11-38": (3, 7, "W"), "K11-1-44": (9, 8, "F"),
                          "K11-30-44": (9, 8, "F"), "K11-40-44": (15, 13, "F")})
        self.assertEqual(sum(r["latest"] == "F" for r in rows), 449)
        self.assertEqual(sum(r["latest"] == "W" for r in rows), 851)
        self.assertNotIn("latest", audit()[0])

    def test_invalid_supplement(self):
        base = followup.read(HERE / "events/events.csv")
        for field, value in (("base_before", "-1"), ("status", "F"), ("before_key", ""),
                             ("after_max", "1"), ("k", "9")):
            rows = copy.deepcopy(base)
            rows[0][field] = value
            with self.assertRaises(ValueError):
                followup.merge_events(audit(), rows)
        for rows in (base[1:], base[1:] + [base[1]]):
            with self.assertRaises(ValueError):
                followup.merge_events(audit(), rows)

    def test_damaged_certificate(self):
        records = json.loads((HERE / "isolation/prices.json").read_text(encoding="utf8"))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bad.json"
            records[0]["limit"] = 0
            path.write_text(json.dumps(records), encoding="utf8")
            with self.assertRaises(ValueError):
                verify_prices.verify(ROOT, path)

    def test_witness_and_damage(self):
        from followup.isolation.independent import load
        graph, names = load(ROOT)
        folder = HERE / "isolation"
        self.assertEqual(witness_costs(folder, graph), {16:195, 17:162, 18:135, 19:111, 20:92})
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "witnesses_16_21.csv"
            (path.parent / "intervals.csv").write_bytes((folder / "intervals.csv").read_bytes())
            rows = followup.read(folder / path.name)
            for row in rows:
                row["color16"] = "1"
            with path.open("w", encoding="utf8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            with self.assertRaisesRegex(ValueError, "witness partition"):
                witness_costs(Path(tmp), graph)

    def test_sensitivity_rejects_corruption(self):
        subprocess.run([sys.executable,"-B","-X","utf8","followup/sensitivity/test_negative.py","."],
                       cwd=ROOT,check=True)

    def test_replay_supplementary_proofs(self):
        # Also exercises the clean-checkout entry point in the current CI workflow.
        with tempfile.TemporaryDirectory() as tmp, patch.object(followup, 'OUTPUT', Path(tmp)):
            result = followup.verify()
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["events"]["latest"], {"F":449,"W":851,"U":0})
        self.assertEqual(result["six"]["B_cells"], {"48":4,"49":32,"50":28})

