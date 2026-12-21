"""공개자료 검증 탭의 사건 검색과 제5판·후속 판정 구분을 검사한다."""
import shutil
import subprocess
import unittest

from webapp.build import build


@unittest.skipUnless(shutil.which("node"), "Node.js 없음")
class EventTable(unittest.TestCase):
    def test_event_search(self):
        js = r"""
        const html = require('fs').readFileSync(0, 'utf8');
        const script = html.split('<script>')[1].split('</script>')[0];
        const nodes = new Map();
        const el = id => {
          if (!nodes.has(id)) nodes.set(id, {value:'',focus(){}});
          return nodes.get(id);
        };
        const ctx = require('vm').createContext({el});
        require('vm').runInContext(script + ';initEvents(el)',ctx);
        const run = s => require('vm').runInContext(s,ctx);
        const assert = require('assert').strict;
        for (const [t,n] of Object.entries({'':1300,F:446,W:836,U:18,new:60,extra:14,open:4})){
          assert.equal(run("rgFilter('', '', '"+t+"').length"),n);
        }
        assert.equal(run("rgFilter('k46-1-69', '46').length"),1);
        assert.equal(run("rgFilter('RG 69 × 1','46').length"),1);
        assert.equal(run("rgFilter('K46-1-69','45').length"),0);
        assert.ok(run("rgFilter('W0001').length")>0);
        assert.ok(run("rgFilter(KO[1]).length")>0);
        const body = () => el('rg-rows').innerHTML;
        assert.ok(el('rg-prev').disabled);
        assert.equal((body().match(/<tr/g)||[]).length,20);
        el('rg-next').onclick();
        assert.ok(!el('rg-prev').disabled);
        el('rg-type').value='extra';
        el('rg-type').onchange();
        assert.ok(el('rg-next').disabled && el('rg-prev').disabled);
        assert.equal((body().match(/후속 확인/g)||[]).length,14);
        assert.match(body(),/X\d{4}/);
        el('rg-query').value='K46-1-69';
        el('rg-query').oninput();
        assert.ok(el('rg-grid').hidden);
        el('rg-reset').onclick();
        assert.ok(!el('rg-grid').hidden);
        el('rg-type').value='F';
        el('rg-type').onchange();
        assert.match(body(),/전 하한 .*후 상한/);
        """
        page = build()
        self.assertIn("7,546", page)
        self.assertIn("428칸", page)
        result = subprocess.run(["node", "-e", js], input=page, text=True, encoding="utf-8", capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr[-1600:])
