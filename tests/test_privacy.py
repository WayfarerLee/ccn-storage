"""공개하면 안 되는 내용이 저장소에 들어오지 않았는지 확인한다."""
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
            self.assertIn(f.suffix, kinds, f)
            self.assertLess(f.stat().st_size, 5_000_000, f)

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
