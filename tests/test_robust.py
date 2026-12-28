"""Regression and failure tests for the two-record investigation."""
from pathlib import Path
import csv
import json
import re
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / "followup" / "robust"


class Robust(unittest.TestCase):
    def test_certificates(self):
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(F / "verify.py"), "--deep"],
                       cwd=ROOT, check=True)

    def test_page_includes_every_stage(self):
        page = (ROOT / "docs/index.html").read_text(encoding="utf8")
        data = json.loads(re.search(r"const ROBUST=(.+);", page)[1])
        self.assertEqual([v["q"] for v in data.values()], [50, 50, 51, 52, 53, 70])
        with (F / "nested.csv").open(encoding="utf8", newline="") as fp:
            stage = list(csv.DictReader(fp))
        self.assertEqual(len(stage), 294)
        for row in stage:
            got = data[row["scope"]]["rows"][row["k"]]
            self.assertEqual(got[:2], [int(row["lower"]), int(row["original_I"])])
        self.assertEqual(data["Review"]["rows"]["23"], [58, 244, 178, 0, 1886])
        self.assertEqual(data["Duo"]["m"], {"48": 2, "49": 3})

    def test_invalid_witnesses_rejected(self):
        code = """
import numpy as np
from results import valid
d = np.array([[0,2,0],[2,0,0],[0,0,0]])
assert valid(d,[0,1],np.array([1,2,2])) == 2
for cl, x in [([0,0],[1,2,1]),([0,2],[1,2,1]),([0,1],[1,1,2]),([0,1],[1,3,1])]:
    try:
        valid(d,cl,np.array(x))
    except ValueError:
        continue
    raise AssertionError((cl,x))
"""
        subprocess.run([sys.executable, "-B", "-c", code], cwd=F, check=True)
