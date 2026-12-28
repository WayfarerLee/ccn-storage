"""Independently replay the post-review certificates as part of CI."""
from pathlib import Path
import subprocess
import sys
import unittest

class Reclassification(unittest.TestCase):
    def test_replay(self):
        root=Path(__file__).resolve().parents[1]
        subprocess.run([sys.executable, "-B", str(root/"followup/reclassification/verify.py")],cwd=root,check=True)
