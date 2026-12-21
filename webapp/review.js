// Embedded by build.py. No network request is needed to compute this report.
const CLIQUE=__CLIQUE__, SOURCE_HASHES=__SOURCE_HASHES__;
function reviewSnapshot(clique=CLIQUE){
  const L=levels(),counts=[0,0,0],tests=[];
  function test(name,got,want){
    tests.push({name,got,expected:want,pass:got===want});
  }
  test('기록 수',N,767);
  test('고유 기록 번호',ROW.size,767);
  test('공식 카드 근거',REC.filter(r=>r[4]===1).length,559);
  test('그룹 쌍 규칙',Object.keys(REL).length,2346);
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)counts[L[i*N+j]]++;
  test('전체 쌍',counts.reduce((a,b)=>a+b,0),293761);
  ['적합','주의','비적합'].forEach((label,i)=>test(label+' 쌍',counts[i],[123930,69169,100662][i]));
  const vertices=clique.map(t=>ROW.get(t));
  test('클리크 기록 수',vertices.length,48);
  test('등록된 고유 정점',new Set(vertices.filter(Number.isInteger)).size,48);
  let edges=0;
  for(let i=0;i<vertices.length;i++)for(let j=0;j<i;j++)
    if(L[vertices[i]*N+vertices[j]]===2)edges++;
  test('클리크 내부 비적합 쌍',edges,1128);
  const allocations=[];
  for(let k=1;k<=49;k++){
    const labels=stored(k),s=score(labels);
    const valid=labels.length===767&&labels.every(g=>Number.isInteger(g)&&g>0)&&s.groups===k;
    const values=[num(s.bad),num(s.care),s.mean.toFixed(2),s.max.toFixed(2)];
    const pass=valid&&values.every((v,i)=>v===PAPER[k][i]);
    allocations.push({k,valid,incompatible:s.bad,caution:s.care,mean:s.mean,max:s.max,pass});
  }
  test('48군 배치 유효성',allocations[47].valid,true);
  test('48군 안의 비적합 쌍',allocations[47].incompatible,0);
  test('네 지표가 일치한 배치',allocations.filter(s=>s.pass).length,49);
  return {scope:'Embedded base graph, clique, K48 witness and stored scores. No other optimality claims.',
    pass:tests.every(t=>t.pass),tests,clique,allocations,source_sha256_lf:SOURCE_HASHES};
}
async function fileDigest(file){
  if(!globalThis.crypto?.subtle)throw Error('SHA256을 지원하는 브라우저가 필요합니다.');
  const bytes=new Uint8Array(await file.arrayBuffer()),lf=new Uint8Array(bytes.length);
  let n=0;
  for(let i=0;i<bytes.length;i++)if(!(bytes[i]===13&&bytes[i+1]===10))lf[n++]=bytes[i];
  const hash=await crypto.subtle.digest('SHA-256',lf.subarray(0,n));
  return Array.from(new Uint8Array(hash),v=>v.toString(16).padStart(2,'0')).join('');
}
function initReview($){
  const run=$('review-run'),save=$('review-save'),out=$('review-result'),input=$('review-files');
  let report=null,sequence=0,verified={};
  $('clique-list').textContent=CLIQUE.join(' · ');
  const fmt=v=>typeof v==='number'?num(v):(v===true?'유효':v===false?'오류':String(v));
  run.onclick=()=>{
    run.disabled=true;save.disabled=true;report=null;
    out.textContent='관계행렬과 49개 배치를 계산하고 있습니다.';
    setTimeout(()=>{
      try{
        report=reviewSnapshot();
        const rows=report.tests.map(t=>'<tr><td>'+esc(t.name)+'</td><td>'+fmt(t.got)+'</td><td>'+fmt(t.expected)+'</td><td class="'+(t.pass?'ok':'no')+'">'+(t.pass?'일치':'불일치')+'</td></tr>').join('');
        out.innerHTML=(report.pass?'<p class="ok">검산 통과 · 기준 판정에서 최소 48군이 필요합니다.</p>':'<p class="no">불일치가 있습니다. 원자료와 배치를 확인하세요.</p>')+
          '<div class="sc"><table><thead><tr><th>검사 항목</th><th>계산</th><th>대조 기준</th><th>결과</th></tr></thead><tbody>'+rows+'</tbody></table></div>';
        save.disabled=false;
      }catch(e){out.textContent='검산 중단 · '+e.message;}
      finally{run.disabled=false;}
    },20);
  };
  save.onclick=()=>{
    if(!report)return;
    const blob=new Blob([JSON.stringify({...report,selected_files:verified},null,2)+'\n'],{type:'application/json'});
    const a=document.createElement('a');
    a.href=URL.createObjectURL(blob);a.download='ccn-browser-review.json';a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  };
  function showFiles(){
    $('source-result').innerHTML=Object.entries(SOURCE_HASHES).map(([path,hash])=>{
      const label=verified[path];
      return '<p><b>'+path+'</b> · <span class="'+(!label?'mute':label==='일치'?'ok':'no')+'">'+esc(label||'선택 안 함')+'</span><br><code>'+hash+'</code></p>';
    }).join('');
  }
  input.onchange=async()=>{
    const seq=++sequence,files=Array.from(input.files);
    verified={};showFiles();
    for(const [path,hash] of Object.entries(SOURCE_HASHES)){
      const matches=files.filter(f=>f.name===path.split('/').pop());
      if(!matches.length)continue;
      let state;
      try{
        state=matches.length!==1?'같은 이름 중복':matches[0].size>5000000?'파일 크기 초과':
          await fileDigest(matches[0])===hash?'일치':'불일치';
      }catch(e){state='대조 중단 · '+e.message;}
      if(sequence!==seq)return;
      verified[path]=state;showFiles();
    }
  };
  showFiles();
}
