// Embedded by build.py. No network request is needed to compute this report.
const CLIQUE=__CLIQUE__, SOURCE_HASHES=__SOURCE_HASHES__;
const RG_EVENTS=__RG_EVENTS__, ISO_ROWS=__ISO_ROWS__, SIX_CASES=__SIX_CASES__;
const RG_LABEL={F:'필수 감소',W:'회피 가능',U:'미확정'};
const RG_METHOD={pair:'쌍 경계',projection:'사영 경계',dual:'정수 부등식'};

function rgEvidence(r){
  if(r.followup==='U')return [r.before_min,r.after_max];
  return r.method==='witness'?[r.before,r.after]:[r.lower,r.upper];
}

function rgFilter(query='',k='',type=''){
  const q=query.trim().toUpperCase().replace(/\s+/g,'');
  const values=q.match(/^(\d+)(>|→|->|≤|<=)(\d+)$/);
  const side=q.match(/^(전|후)(\d+)$/);
  const pair=q.match(/^(?:RG)?(\d+)[~:×,/-](?:RG)?(\d+)$/);
  const code=q.match(/^(?:RG)?(\d+)$/);
  return RG_EVENTS.filter(r=>{
    if(k&&r.k!==Number(k))return false;
    if(type==='new'&&!(r.old==='U'&&r.v5==='W'))return false;
    if(type==='extra'&&!(r.v5==='U'&&r.followup==='W'))return false;
    if(type==='open'&&r.followup!=='U')return false;
    if(type==='latestF'&&r.latest!=='F')return false;
    if(type==='latestW'&&r.latest!=='W')return false;
    if(RG_LABEL[type]&&r.v5!==type)return false;
    if(!q)return true;
    if(values||side){
      const [a,b]=rgEvidence(r).map(Number);
      if(side)return (side[1]==='전'?a:b)===+side[2];
      if(values[2]==='>'&&a<=b)return false;
      if(['≤','<='].includes(values[2])&&a>b)return false;
      return a===+values[1]&&b===+values[3];
    }
    if(pair)return r.a===Math.min(+pair[1],+pair[2])&&r.b===Math.max(+pair[1],+pair[2]);
    if(code)return r.a===+code[1]||r.b===+code[1];
    if(q.startsWith('ID='))return !!q.slice(3)&&[r.before_id,r.after_id,r.before_key,r.after_key].includes(q.slice(3));
    if(/^K\d+$/.test(q))return r.k===Number(q.slice(1));
    if(/^K\d+-\d+-\d+$/.test(q))return r.event_id===q;
    return [r.event_id,r.before_id,r.after_id,r.before_key,r.after_key,KO[r.a],KO[r.b],EN[r.a],EN[r.b]]
      .some(s=>s.toUpperCase().replace(/\s+/g,'').includes(q));
  });
}

function rgRow(r){
  const badge=key=>'<strong class="rg-'+key+'">'+RG_LABEL[key]+'</strong>';
  const more=s=>'<small>'+esc(s)+'</small>';
  const cell=(name,content)=>'<td data-title="'+name+'">'+content+'</td>';
  let proof='근거 부족';
  if(r.followup==='U'){
    proof='전 최소 '+num(r.before_min)+(r.latest==='F'?' &gt; ':' ≤ ')+'후 최대 '+num(r.after_max)+
      more(r.before_key+' → '+r.after_key);
  }else if(r.method==='witness'){
    proof=num(r.before)+' → '+num(r.after)+'쌍'+more(r.before_id+' → '+r.after_id);
  }else if(RG_METHOD[r.method]){
    proof='전 하한 '+num(r.lower)+' &gt; 후 상한 '+num(r.upper)+more(RG_METHOD[r.method]);
  }
  const changed=r.v5!==r.latest;
  return '<tr'+(changed?' class="changed"':'')+'>'+
    cell('사건 번호','<code>'+esc(r.event_id)+'</code>'+more(r.k+' → '+(r.k-1)+'군'))+
    cell('기본 잔류 쌍',num(r.base_before)+' → '+num(r.base_after)+'쌍'+
      '<small title="'+esc(KO[r.a]+' × '+KO[r.b])+'">RG '+r.a+' × '+r.b+'</small>')+
    cell('제5판',badge(r.v5)+(r.old!==r.v5?more('제4판 미확정'):''))+
    cell('d13a043',badge(r.followup)+(r.v5!==r.followup?more('후속 확인'):''))+
    cell('최신 판정',badge(r.latest)+(r.followup!==r.latest?more('추가 증명'):''))+
    cell('근거',proof)+'</tr>';
}

function initEvents($){
  const query=$('rg-query'),k=$('rg-k'),type=$('rg-type'),prev=$('rg-prev'),next=$('rg-next');
  const pageSize=20;
  let matches=[],start=0;
  const count=t=>rgFilter('','',t).length;
  const byStage=(key,title)=>'<tr><th scope="row">'+title+'</th>'+
    ['F','W','U'].map(t=>'<td class="r rg-'+t+'">'+num(RG_EVENTS.filter(r=>r[key]===t).length)+'</td>').join('')+'</tr>';
  $('rg-overview').innerHTML=byStage('v5','제5판 본표')+byStage('followup','d13a043')+byStage('latest','최신 검산');
  $('rg-followup').textContent='제5판 미확정 '+count('U')+'건 중 공개판 d13a043에서 '+count('extra')+
    '건의 회피 배치를 찾았습니다. 남은 '+count('open')+'건 중 '+RG_EVENTS.filter(r=>r.followup==='U'&&r.latest==='F').length+
    '건은 반드시 감소하고 '+RG_EVENTS.filter(r=>r.followup==='U'&&r.latest==='W').length+'건은 감소를 피할 수 있습니다.';
  k.innerHTML='<option value="">전체</option>'+[...new Set(RG_EVENTS.map(r=>r.k))].sort((a,b)=>b-a)
    .map(n=>'<option value="'+n+'">'+n+' → '+(n-1)+'군</option>').join('');
  function render(){
    const end=Math.min(start+pageSize,matches.length);
    $('rg-count').textContent=end?num(matches.length)+'건 중 '+num(start+1)+'~'+num(end)+'건':'검색 조건에 맞는 사건이 없습니다.';
    $('rg-rows').innerHTML=matches.slice(start,end).map(rgRow).join('');
    $('rg-grid').hidden=!end;
    prev.disabled=start===0;
    next.disabled=end===matches.length;
  }
  function apply(){
    matches=rgFilter(query.value,k.value,type.value);
    start=0;
    render();
  }
  query.oninput=apply;
  k.onchange=type.onchange=apply;
  prev.onclick=()=>{if(!prev.disabled){start-=pageSize;render()}};
  next.onclick=()=>{if(!next.disabled){start+=pageSize;render()}};
  $('rg-reset').onclick=()=>{query.value=k.value=type.value='';apply();query.focus()};
  apply();
}

function initSupplement($){
  const line=(label,values)=>'<tr><th scope="row">'+label+'</th>'+
    values.map(x=>'<td class="r">'+num(x)+'</td>').join('')+'</tr>';
  $('iso-rows').innerHTML=ISO_ROWS.map(r=>line(r.k+'군',[r.free,r.lower,r.upper,r.upper-r.lower])).join('');
  $('six-rows').innerHTML=[['min_groups','자유 재배정'],['A_cells','A 유지'],['B_cells','B 유지']]
    .map(([key,label])=>line(label,[48,49,50].map(n=>SIX_CASES.filter(r=>r[key]===n).length))).join('');
  const mask=$('six-mask');
  mask.innerHTML=SIX_CASES.map((r,i)=>'<option value="'+i+'">'+i+
    (i===0?' · 기준':i===63?' · 여섯 건 모두':' · '+r.ids.split(';').length+'건 변경')+'</option>').join('');
  mask.value='63';
  function show(){
    const r=SIX_CASES[Number(mask.value)];
    $('six-changed').textContent='변경 기록 '+(r.ids?r.ids.split(';').join(', '):'없음')+
      ' · 등급 변동 '+num(r.changed)+'쌍 · 신규 비적합 '+num(r.added)+'쌍 · 전체 비적합 '+
      num(r.incompatible)+'쌍 · 자유 재배정 최소 '+r.min_groups+'구획';
    $('six-case').innerHTML=line('A 유지',[r.A_initial,r.A_cells])+line('B 유지',[r.B_initial,r.B_cells]);
  }
  mask.onchange=show;
  show();
}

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
  initEvents($);
  initSupplement($);
  for(const [button,target] of [['events','rg'],['iso','iso'],['six','six'],['run','run']]){
    $('to-'+button).onclick=()=>{const title=$(target+'-title');title.focus();title.scrollIntoView()};
  }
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
