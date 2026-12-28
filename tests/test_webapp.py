"""웹앱이 최신 자료로 만들어졌고 파이썬과 같은 답을 내는지 확인한다."""
import csv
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

    def test_conditional_table(self):
        html = PAGE.read_text(encoding="utf-8")
        with (ROOT / "followup" / "isolation" / "results48.csv").open(encoding="utf-8-sig", newline="") as fp:
            rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(fp)]
        self.assertEqual(json.loads(re.search(r"const ISO48=(\[.*?\]);", html)[1]), rows)
        self.assertEqual([r["k"] for r in rows], list(range(1, 49)))
        self.assertTrue(all(r["lower"] == r["upper"] and r["extra_min"] == r["extra_max"] for r in rows))
        self.assertIn("조건부 최솟값 48건 확정", html)
        self.assertNotIn('<option value="range">', html)
        self.assertEqual([r["k"] for r in rows if r["extra_min"] > 0], list(range(2, 27)))
        self.assertEqual([r["lower"] for r in rows[1:3]], [28871, 13146])
        self.assertEqual([r["extra_min"] for r in rows[1:3]], [66, 149])
        prior = json.loads(re.search(r"const ISO_PRIOR=(\{.*?\});", html)[1])
        self.assertEqual([prior[str(k)] for k in range(4, 12)], [
            [7396, 7560], [4512, 4623], [2931, 2992], [1932, 2042],
            [1408, 1474], [1031, 1103], [751, 804], [545, 599],
        ])
        for r in rows[3:11]:
            prev_lo, prev_hi = prior[str(r["k"])]
            self.assertLessEqual(prev_lo, r["lower"])
            self.assertLessEqual(r["lower"], r["upper"])
            self.assertEqual(r["upper"], prev_hi)
            self.assertEqual((r["extra_min"], r["extra_max"]), (r["lower"] - r["free"], r["upper"] - r["free"]))
        self.assertEqual([r["lower"] for r in rows[11:14]], [465, 370, 302])
        self.assertIn("python -B followup/isolation/verify48.py . --workers 7</pre>", html)
        self.assertIn("python -B followup/isolation/verify48.py . --workers 7 --full</pre>", html)
        self.assertIn("12~21군의 하한과 상한 대조", html)
        self.assertNotIn("4~11군은 최솟값의 범위만", html)

    @unittest.skipUnless(shutil.which("node"), "Node.js 없음")
    def test_conditional_selector(self):
        js = r"""
        const html = require('fs').readFileSync(process.argv[1], 'utf8');
        const script = html.split('<script>')[1].split('</script>')[0];
        const assert = require('assert').strict, nodes = new Map();
        const el = id => {
          if (!nodes.has(id)) nodes.set(id, {value:'', setAttribute(k, v){this[k] = v;}});
          return nodes.get(id);
        };
        require('vm').runInNewContext(script + ';initIsolation48(el)', {el});
        const choose = el('iso-k'), slider = el('iso-slider'), filter = el('iso-filter');
        assert.equal(choose.value, '4');
        assert.equal(el('iso-cost').textContent, '7,560쌍');
        assert.equal(el('iso-extra').textContent, '+232쌍');
        const history = () => el('iso-history-rows').innerHTML;
        const historyText = () => history().replace(/<[^>]*>/g, ' ').replace(/\s+/g, ' ');
        assert.equal((history().match(/<tr\b/g)||[]).length, 8);
        assert.match(historyText(), /4군 7,396~7,560 7,560 \+164 7,328 \+232/);
        assert.match(historyText(), /5군 4,512~4,623 4,623 \+111 4,501 \+122/);
        assert.match(historyText(), /11군 545~599 599 \+54 523 \+76/);
        choose.value = '5'; choose.onchange();
        assert.equal(el('iso-cost').textContent, '4,623쌍');
        assert.equal(el('iso-extra').textContent, '+122쌍');
        assert.match(history(), /aria-current="true"><th[^>]*>5군/);
        slider.value = '12'; slider.oninput();
        assert.equal(choose.value, '12');
        assert.equal(el('iso-extra').textContent, '+58쌍');
        choose.value = '27'; choose.onchange();
        assert.equal(slider.value, '27');
        assert.equal(el('iso-extra').textContent, '0쌍');
        for (const [key, count] of [['all',48],['conflict',25],['same',23]]) {
          filter.value = key; filter.onchange();
          assert.equal((el('iso-all-rows').innerHTML.match(/<tr\b/g)||[]).length, count);
        }
        assert.doesNotMatch(el('iso-all-rows').innerHTML, /~/);
        """
        subprocess.run(["node", "-e", js, str(PAGE)], capture_output=True, text=True,
                       encoding="utf-8", check=True)

    def test_route_table(self):
        html = PAGE.read_text(encoding="utf-8")
        with (ROOT / "followup/route/results.csv").open(encoding="utf-8-sig", newline="") as fp:
            rows = [{k: v if k == "status" else int(v) for k, v in r.items()} for r in csv.DictReader(fp)]
        self.assertEqual(json.loads(re.search(r"const ROUTE49=(\[.*?\]);", html)[1]), rows)
        self.assertEqual([r["k"] for r in rows], list(range(48, 0, -1)))
        self.assertEqual(rows[-1]["published_total"], 10025)
        self.assertEqual([r["k"] for r in rows if r["status"] == "exact"], list(range(48, 26, -1)))
        iso = json.loads(re.search(r"const ISO48=(\[.*?\]);", html)[1])
        for n, r in enumerate(rows):
            self.assertEqual(r["conditional"], iso[r["k"] - 1]["upper"])
            self.assertEqual(r["status"], "exact" if r["lower"] == r["upper"] else "open")
            self.assertLessEqual(r["lower"], r["upper"])
            self.assertLessEqual(r["upper"], r["route_total"])
            for path in ("route", "published"):
                self.assertEqual(sum(x[path + "_step"] for x in rows[:n + 1]), r[path + "_total"])

    @unittest.skipUnless(shutil.which("node"), "Node.js 없음")
    def test_route_selector(self):
        js = r"""
        const html = require('fs').readFileSync(process.argv[1], 'utf8');
        const script = html.split('<script>')[1].split('</script>')[0];
        const assert = require('assert').strict, nodes = new Map();
        const el = id => {
          if (!nodes.has(id)) nodes.set(id, {style:{}, setAttribute(k, v){this[k] = v;},
              focus(){this.focused=true}, scrollIntoView(){this.scrolled=true}});
          return nodes.get(id);
        };
        const rows = require('vm').runInNewContext(script + ';initRoute49(el);ROUTE49', {el});
        assert.ok(el('route-summary').textContent.includes('1,613건'));
        assert.ok(el('route-summary').textContent.includes('최솟값은 아직 확정되지 않았습니다'));
        const pick = el('route-k'), slider = el('route-slider'), fmt = n => n.toLocaleString('en-US');
        assert.equal(pick.value, '1');
        assert.equal((pick.innerHTML.match(/<option/g)||[]).length, 48);
        assert.ok(el('route-summary').textContent.includes('10,025건'));
        assert.ok(el('route-summary').textContent.includes(fmt(rows[47].route_total)+'건'));
        assert.match(el('route-conflicts').innerHTML,/34군 20건 → 33군 38건/);
        assert.match(el('route-conflicts').innerHTML,/33군 38건 → 32군 70건/);
        assert.match(el('route-conflicts').innerHTML,/28군 78건 → 27군 101건/);
        for (const r of rows){
          if (r.k%2) {slider.value=String(r.k);slider.oninput()}
          else {pick.value=String(r.k);pick.onchange()}
          assert.equal(slider.value,String(r.k));
          assert.equal(pick.value,String(r.k));
          assert.equal(slider['aria-valuetext'],r.k+'군');
          assert.equal(el('route-step-label').textContent,(r.k+1)+'→'+r.k+'군 이동');
          for(const name of ['published','route']){
            assert.equal(el(name+'-step').textContent,fmt(r[name+'_step'])+'건');
            assert.equal(el(name+'-total').textContent,fmt(r[name+'_total'])+'건');
            const width=parseFloat(el(name+'-bar').style.width);
            assert.ok(width>0 && width<=100);
          }
          assert.ok(el('route-reading').textContent.includes(fmt(r.conditional)+'쌍'));
          const bounds=el('route-range').textContent;
          assert.ok(bounds.endsWith(r.status==='exact'?fmt(r.lower)+'건 확정':
                                    fmt(r.lower)+'~'+fmt(r.upper)+'건 · 미확정'));
          if (r.status==='exact' && r.route_total>r.lower){
            assert.ok(el('route-status').textContent.includes(fmt(r.route_total-r.lower)+'건 더'));
          }
        }
        el('to-route').onclick();
        assert.ok(el('route-title').focused && el('route-title').scrolled);
        """
        subprocess.run(["node", "-e", js, str(PAGE)], capture_output=True, text=True,
                       encoding="utf-8", check=True)

    def test_loads_nothing_from_outside(self):
        html = PAGE.read_text(encoding="utf-8")
        # Only these explicit navigation links may leave the self-contained page.
        for suffix in ("", "/blob/main/REVIEW.md", "/blob/main/CLAIMS.csv", "/blob/main/EDITION5.md",
                       "/blob/main/followup/README_KO.md", "/blob/main/followup/route/README_KO.md",
                       "/blob/main/followup/route/results.csv", "/blob/main/followup/tradeoff/README_KO.md",
                       "/blob/main/followup/reclassification/README.md",
                       "/blob/main/followup/robust/README.md"):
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
