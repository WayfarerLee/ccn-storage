// tests/test_web_warnings.py가 메모리에서 만든 HTML을 표준 입력으로 받는다.
const fs = require('fs'), vm = require('vm'), crypto = require('crypto');
const html = fs.readFileSync(0, 'utf8');
const script = html.match(/<script>([\s\S]*?)<\/script>/)[1];
const hash = crypto.createHash('sha256');
const stats = vm.runInNewContext(script + `
(() => {
  let pairs=0, variantsCount=0, holds=0, additional=0, changedToI=0;
  for (let i=0; i<N; i++) for (let j=i+1; j<N; j++) {
    const rows=variants(REC[i], REC[j]);
    pairs++;
    holds+=Number(deferred(rows));
    additional+=Number(rows[0].extra.length>0);
    changedToI+=Number(rows[0].g===0 && rows.some(r=>r.g===2));
    for (const r of rows) {
      variantsCount++;
      write([r.g, r.direct.slice().sort().join(','), r.extra.slice().sort().join(',')].join('|')+'\\n');
    }
  }
  return {pairs, variantsCount, holds, additional, changedToI};
})()`, {write: s=>hash.update(s)});

// 실제 조회 함수가 카드와 상대 표에 쓰는 문구를 최소한의 DOM으로 검사한다.
const nodes = new Map();
function el(id) {
  if (!nodes.has(id)) nodes.set(id, {value:'', innerHTML:'', textContent:'', style:{}, setAttribute(){}, append(){}});
  return nodes.get(id);
}
el('f').value='9';
// In a browser a single-select defaults to its first option. The mock has no HTML parser.
const scopes=[...html.match(/<select id="rb-scope">([\s\S]+?)<\/select>/)[1].matchAll(/<option value="(\w+)">/g)].map(m=>m[1]);
el('rb-scope').value=scopes[0];
vm.runInNewContext(script, {
  document:{getElementById:el, createElement:()=>({})}, URLSearchParams,
  location:{hash:'#a=T0112&b=T0394'}
});
const hold = el('grade').innerHTML, detail = el('out').innerHTML;
const rows = el('list').innerHTML.split('<tr>'), index = rows.findIndex(x=>x.includes('T0394'));
const listShowsChange = index>=0 && rows[index].includes('판정 보류') &&
  /기준 × 기준.*>적합</.test(rows[index]) && /대안 × 기준.*>비적합</.test(rows[index+1]);
const assert = require('assert').strict;
assert.deepEqual(scopes,['Duo','Consensus','Legacy','Review','Mix','Cards']);
for(const scope of scopes){
  el('rb-scope').value=scope;
  el('rb-scope').onchange();
  for(let k=1;k<=49;k++){
    el('rb-k').value=String(k);
    el('rb-k').onchange();
    const text=el('rb-answer').innerHTML;
    assert.ok(text.includes('>'+k+'군의 조건<'));
    assert.ok(text.includes('비적합 0쌍'));
    assert.doesNotMatch(text,/undefined|NaN/);
  }
}
// Only test input shape. Deliberately invalid check digits, no real identifiers.
for(const query of ['00-00-1','CAS 00-00-1','0000000-00-2',' 00‑00‑1 ']){
  el('a').value=query;
  el('a').oninput();
  assert.match(el('ca').textContent,/CAS 등록번호 검색을 지원하지/);
  assert.match(el('grade').innerHTML,/판정할 수 없음/);
  assert.equal(el('out').innerHTML,'');
}
el('a').value='T0005';
el('a').oninput();
assert.equal(el('ca').textContent,'');
assert.ok(el('out').innerHTML.length>0);
el('a').value='T0001';
el('b').value='T0108';
el('a').oninput();
const both = el('out').innerHTML;
el('b').value='T0001';
el('b').oninput();
const same = el('grade').innerHTML;
console.log(JSON.stringify({stats, hash:hash.digest('hex'), hold, detail, listShowsChange, both, same}));
