"""공개하면 안 되는 내용이 저장소에 들어오지 않았는지 확인한다."""
import json
import re
import subprocess
import unittest
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SKIP = {".git", "results", "__pycache__", ".venv", "venv"}


def files():
    for f in sorted(ROOT.rglob("*")):
        if f.is_file() and not SKIP & set(f.relative_to(ROOT).parts):
            yield f


def cas_numbers(text):
    """CAS 등록번호의 모양이면서 끝자리 검사까지 맞는 글자"""
    for m in re.finditer(r"(?<![\d-])(\d{2,7})-(\d\d)-(\d)(?![\d-])", text):
        digits = (m[1] + m[2])[::-1]
        if sum((i + 1) * int(x) for i, x in enumerate(digits)) % 10 == int(m[3]):
            yield m[0]


class Privacy(unittest.TestCase):
    def test_the_cas_test_works(self):
        self.assertEqual(list(cas_numbers("x " + "-".join(("7732", "18", "5")) + " " + "-".join(("7732", "18", "4")))), ["-".join(("7732", "18", "5"))])

    def test_text_files(self):
        private = re.compile(r"[A-Za-z]:[\\/]+Users|/home/\w+/|/c/Users|AppData|[\w.]+@(gmail|naver|daum|hanmail|outlook)\.", re.I)
        for f in files():
            if f.suffix == ".npz":
                continue
            text = f.read_text(encoding="utf-8-sig")
            self.assertEqual(list(cas_numbers(text)), [], f"CAS 등록번호: {f.relative_to(ROOT)}")
            if f.name != "test_privacy.py":
                self.assertIsNone(private.search(text), f"개인 정보나 절대 경로: {f.relative_to(ROOT)}")

    def test_only_known_kinds_of_files(self):
        kinds = {".py", ".csv", ".json", ".cpp", ".md", ".html", ".js", ".txt", ".yml", ".cff", ".npz", ""}
        for f in files():
            if f.suffix == ".jsonl":
                self.assertIn(f.relative_to(ROOT).as_posix(), {
                    "followup/random/examples.jsonl",
                    "followup/random/noncolor.jsonl",
                    "followup/random/refined.jsonl",
                })
            else:
                self.assertIn(f.suffix, kinds, f)
            self.assertLess(f.stat().st_size, 5_000_000, f)

    def test_simulation_witnesses(self):
        # Only the sampling frame is text. Witnesses use numeric positions and counts.
        fields = {
            "examples": (15, "scope n rep I C U L K G post_C base_C profiles M light light_I light_C light_peak "
                             "hub hub_I hub_C hub_peak plan plan_I plan_C plan_peak cap4 cap4_I cap4_C cap4_peak "
                             "sample clique colors base"),
            "noncolor": (180, "scope n rep k core nodes clique"),
            "refined": (249, "scope n rep clique colors L U"),
        }
        for name, (count, keys) in fields.items():
            f = ROOT / "followup" / "random" / (name + ".jsonl")
            lines = f.read_text(encoding="utf-8-sig").splitlines()
            self.assertEqual(len(lines), count, f)
            for line in lines:
                row = json.loads(line)
                self.assertEqual(set(row), set(keys.split()), f)
                self.assertIn(row.pop("scope"), ("all", "strict", "novel", "holdout"))
                for value in row.values():
                    self.assertTrue(type(value) is int or
                                    (isinstance(value, list) and all(type(n) is int for n in value)), f)

    def test_arrays_hold_numbers_only(self):
        for f in files():
            if f.suffix == ".npz":
                with np.load(f, allow_pickle=False) as z:
                    self.assertTrue(all(z[k].dtype.kind in "uif" for k in z.files))


class File_list(unittest.TestCase):
    def test_hashes(self):
        """SHA256SUMS.txt가 지금 있는 파일과 같은지 확인한다."""
        import sys
        r = subprocess.run([sys.executable, "-B", str(ROOT / "tools" / "hashes.py"), "--check"], capture_output=True, text=True, encoding="utf-8")
        self.assertEqual(r.returncode, 0, r.stdout + r.stderr)


if __name__ == "__main__":
    unittest.main()
