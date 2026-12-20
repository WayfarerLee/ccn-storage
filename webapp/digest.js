// 웹앱의 계산 부분을 화면 없이 실행하여 결과를 적는다. tests/test_webapp.py가 파이썬의 결과와 견준다.
//   node webapp/digest.js docs/index.html
const fs = require('fs'), vm = require('vm'), crypto = require('crypto');
const html = fs.readFileSync(process.argv[2], 'utf8');
const script = html.match(/<script>([\s\S]*)<\/script>/)[1];
const out = vm.runInNewContext(script + `
;(() => {
  const L = levels(), text = [];
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) text.push(L[i * N + j]);
  const spans = [];
  for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) if (REC[i][3] || REC[j][3]) spans.push(span(REC[i], REC[j]).join(''));
  return { records: N, levels: text.join(''), spans: spans.join(','),
    scores: Array.from({ length: 49 }, (_, k) => { const s = score(stored(k + 1)); return [s.groups, s.bad, s.care, s.mean.toFixed(6), s.max.toFixed(6)] }),
    found: ['아세톤', 't0010', '아세', '없는 물질', ''].map(q => { const f = find(q); return [f.hit && f.hit[0], f.near.length] }) };
})()`, {});
const sha = s => crypto.createHash('sha256').update(s).digest('hex');
console.log(JSON.stringify({ ...out, levels: sha(out.levels), pairs: out.levels.length, spans: sha(out.spans) }));
