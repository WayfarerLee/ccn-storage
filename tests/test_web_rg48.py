"""공개 검산 탭의 세 판본, 사건별 근거 검색과 48구획 및 64가지 결과를 검사한다."""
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
        require('vm').runInContext(script + ';initEvents(el);initSupplement(el)',ctx);
        const run = s => require('vm').runInContext(s,ctx);
        const assert = require('assert').strict;
        for (const [t,n] of Object.entries({'':1300,F:446,W:836,U:18,new:60,extra:14,open:4,latestF:449,latestW:851})){
          assert.equal(run("rgFilter('', '', '"+t+"').length"),n);
        }
        assert.equal(run("rgFilter('k46-1-69', '46').length"),1);
        assert.equal(run("rgFilter('RG 69 × 1','46').length"),1);
        assert.equal(run("rgFilter('K46-1-69','45').length"),0);
        assert.ok(run("rgFilter('W0001').length")>0);
        assert.ok(run("rgFilter(KO[1]).length")>0);
        const tableText = id => el(id).innerHTML.replace(/<[^>]*>/g,' ').replace(/\s+/g,' ').trim();
        assert.match(tableText('rg-overview'),/제5판 본표 446 836 18 d13a043 446 850 4 최신 검산 449 851 0/);
        assert.match(el('rg-followup').textContent,/남은 4건 중 3건/);
        for(const [q,n] of [['9>8',2],['3→7',1],['3<=7',1],['3>7',0],['전15',1],['후8',2],
                            ['K11_30',1],['id=k18',1],['K10_40',1],['K11_1',1]]){
          assert.equal(run("rgFilter('"+q+"','','open').length"),n,q);
        }
        assert.equal(run("rgFilter('K11-1-44','','latestF').length"),1);
        assert.equal(run("rgFilter('K11-1-44','','latestW').length"),0);
        const body = () => el('rg-rows').innerHTML;
        assert.ok(el('rg-prev').disabled);
        assert.equal((body().match(/<tr/g)||[]).length,20);
        el('rg-next').onclick();
        assert.ok(!el('rg-prev').disabled);
        el('rg-type').value='open';
        el('rg-type').onchange();
        assert.equal((body().match(/추가 증명/g)||[]).length,4);
        assert.match(body(),/전 최소 3 ≤ 후 최대 7/);
        assert.match(body(),/전 최소 15 &gt; 후 최대 13/);
        assert.match(body(),/K11_30 → K10_30/);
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
        assert.equal((el('iso-rows').innerHTML.match(/<tr>/g)||[]).length,10);
        assert.match(tableText('iso-rows'),/16군 178 195 195 0/);
        assert.match(tableText('iso-rows'),/21군 73 77 77 0/);
        assert.equal((el('six-mask').innerHTML.match(/<option/g)||[]).length,64);
        assert.match(tableText('six-rows'),/자유 재배정 8 56 0 A 유지 0 64 0 B 유지 4 32 28/);
        assert.match(el('six-changed').textContent,/837쌍 .*411쌍 .*101,073쌍/);
        assert.equal(tableText('six-case'),'A 유지 64 49 B 유지 73 50');
        el('six-mask').value='0';
        el('six-mask').onchange();
        assert.match(el('six-changed').textContent,/변경 기록 없음/);
        assert.equal(tableText('six-case'),'A 유지 52 49 B 유지 56 48');
        el('six-mask').value='1';
        el('six-mask').onchange();
        assert.match(el('six-changed').textContent,/변경 기록 T0804 ·/);
        assert.equal(tableText('six-case'),'A 유지 56 49 B 유지 61 49');
        """
        page = build()
        self.assertIn("7,546", page)
        self.assertIn("428칸", page)
        self.assertIn("python -m ccn.followup", page)
        self.assertIn("48군 증명과 49개 배치 채점만", page)
        result = subprocess.run(["node", "-e", js], input=page, text=True, encoding="utf-8", capture_output=True)
        self.assertEqual(result.returncode, 0, result.stderr[-1600:])
