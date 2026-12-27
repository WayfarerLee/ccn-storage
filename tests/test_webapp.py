"""웹앱이 최신 자료로 만들어졌고 파이썬과 같은 답을 내는지 확인한다."""
import hashlib
import json
import re
import shutil
import subprocess
import sys
import unittest
import numpy as np
from ccn.data import ALTERNATIVE, GROUPS, IDS, MATERIALS, ROOT, minimum
from ccn.graph import base, levels
from ccn.index import blocks, score

PAGE = ROOT / "docs" / "index.html"


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


class Webapp(unittest.TestCase):
    def test_up_to_date(self):
        sys.path.insert(0, str(ROOT / "webapp"))
        import build
        self.assertEqual(PAGE.read_text(encoding="utf-8"), build.build())

    def test_loads_nothing_from_outside(self):
        html = PAGE.read_text(encoding="utf-8")
        # Only these explicit navigation links may leave the self-contained page.
        for suffix in ("", "/blob/main/REVIEW.md", "/blob/main/CLAIMS.csv", "/blob/main/EDITION5.md", "/blob/main/followup/README_KO.md"):
            anchor = '<a href="https://github.com/WayfarerLee/ccn-storage' + suffix + '" target="_blank" rel="noopener noreferrer">'
            self.assertEqual(html.count(anchor), 1)
            html = html.replace(anchor, "<a>")
        self.assertIsNone(re.search(r"https?://|<script[^>]+src|<link[^>]+stylesheet|fetch\(|XMLHttpRequest|sendBeacon|WebSocket|localStorage|document\.cookie", html))
        self.assertIn("default-src 'none'", html)

    @unittest.skipUnless(shutil.which("node"), "Node.js 없음")
    def test_browser_proof_rejects_invalid_clique_and_checks_source_hashes(self):
        js = """
        const script = require('fs').readFileSync(process.argv[1], 'utf8').split('<script>')[1].split('</script>')[0];
        const result = require('vm').runInNewContext(script +
          ';[reviewSnapshot(), reviewSnapshot(CLIQUE.map(()=>CLIQUE[0])).pass, reviewSnapshot(CLIQUE.slice(1)).pass]', {});
        console.log(JSON.stringify(result));
        """
        r = subprocess.run(["node", "-e", js, str(PAGE)], capture_output=True, text=True,
                           encoding="utf-8", check=True)
        report, duplicate, short = json.loads(r.stdout)
        self.assertTrue(report["pass"])
        self.assertFalse(duplicate or short)
        self.assertEqual(len(report["allocations"]), 49)
        self.assertEqual(len(report["source_sha256_lf"]), 6)
        for path, checksum in report["source_sha256_lf"].items():
            self.assertEqual(hashlib.sha256((ROOT / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest(), checksum)

    @unittest.skipUnless(shutil.which("node"), "Node.js 없음")
    def test_same_answers(self):
        r = subprocess.run(["node", str(ROOT / "webapp" / "digest.js"), str(PAGE)], capture_output=True, text=True, encoding="utf-8", check=True)
        got, m, n = json.loads(r.stdout), base(), len(IDS)
        up = np.triu_indices(n, 1)
        self.assertEqual((got["records"], got["pairs"]), (n, n * (n - 1) // 2))
        self.assertEqual(got["levels"], digest("".join(map(str, m[up].tolist()))))        # 293,761쌍 모두
        for k, row in enumerate(got["scores"], 1):
            s = score(blocks(minimum(k)))
            self.assertEqual(row[:3], [k, s["incompatible"], s["caution"]])
            self.assertAlmostEqual(float(row[3]), float(s["mean"]), 5)
            self.assertAlmostEqual(float(row[4]), float(s["maximum"]), 5)
        other = [ALTERNATIVE.get(t, g) for t, g in zip(IDS, GROUPS)]
        both = levels(list(GROUPS) + other)                          # 기준과 다른 판정의 네 가지 조합
        out = []
        for i in range(n):
            for j in range(i + 1, n):
                a, b = IDS[i] in ALTERNATIVE, IDS[j] in ALTERNATIVE
                if a or b:
                    out.append("".join(map(str, sorted({int(both[x, y]) for x in ([i, n + i] if a else [i]) for y in ([j, n + j] if b else [j])}))))
        self.assertEqual(got["spans"], digest(",".join(out)))
        acetone = next(r["id"] for r in MATERIALS if r["name_ko"].split(";")[0] == "아세톤")
        self.assertEqual(got["found"][:2], [[acetone, 0], [acetone, 0]])
        self.assertTrue(got["found"][2][0] is None and got["found"][2][1] > 1)
        self.assertEqual(got["found"][3:], [[None, 0], [None, 0]])


if __name__ == "__main__":
    unittest.main()
