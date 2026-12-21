"""웹앱의 기준·대안 등급, 경고 코드와 판정 보류 표시를 공개 자료로 검산한다."""
import hashlib
import itertools
import json
import shutil
import subprocess
import unittest
from functools import lru_cache

from ccn.data import ALTERNATIVE, GROUPS, IDS, PAIR_HAZARDS, PAIR_LEVEL, ROOT
from webapp.build import build


@lru_cache(maxsize=None)
def warning_line(a, b):
    pairs = list(itertools.product(a, b))
    grade = max(PAIR_LEVEL[p] for p in pairs)
    all_codes = set().union(*(PAIR_HAZARDS[p] for p in pairs)) - {"NR"}
    direct = set().union(*(PAIR_HAZARDS[p] for p in pairs if PAIR_LEVEL[p] == grade)) - {"NR"}
    extra = all_codes - direct
    return f"{grade}|{','.join(sorted(direct))}|{','.join(sorted(extra))}\n".encode()


@unittest.skipUnless(shutil.which("node"), "Node.js 없음")
class WebWarnings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        proc = subprocess.run(["node", str(ROOT / "webapp" / "warnings_test.js")],
                              input=build(), capture_output=True, text=True, encoding="utf-8")
        if proc.returncode:
            raise RuntimeError(proc.stderr[-1800:])
        cls.got = json.loads(proc.stdout)

    def test_all_judgments(self):
        """대안 두 개에 각각 해당하는 쌍에서는 네 조합을 모두 대조한다."""
        options = [[g, ALTERNATIVE[t]] if t in ALTERNATIVE else [g] for t, g in zip(IDS, GROUPS)]
        digest = hashlib.sha256()
        for first, second in itertools.combinations(options, 2):
            for a, b in itertools.product(first, second):
                digest.update(warning_line(a, b))
        self.assertEqual(self.got["hash"], digest.hexdigest())
        self.assertEqual(self.got["stats"], {
            "pairs": 293761, "variantsCount": 303797, "holds": 1131,
            "additional": 17829, "changedToI": 14,
        })

    def test_changed_grade_is_deferred(self):
        self.assertIn("판정 보류", self.got["hold"])
        self.assertIn("기준 × 기준", self.got["detail"])
        self.assertIn("대안 × 기준", self.got["detail"])
        self.assertIn(">적합<", self.got["detail"])
        self.assertIn(">비적합<", self.got["detail"])
        self.assertTrue(self.got["listShowsChange"])
        self.assertIn("판정할 수 없음", self.got["same"])

    def test_extra_warning_and_group_range(self):
        detail = self.got["both"]
        self.assertIn("직접 경고", detail)
        self.assertIn("부가 경고", detail)
        self.assertRegex(detail, r"<td>R1 [^<]+</td><td>UR [^<]+</td>")
        self.assertIn(">49</option>", detail)
        self.assertEqual(detail.count("</option>"), 49)


if __name__ == "__main__":
    unittest.main()
