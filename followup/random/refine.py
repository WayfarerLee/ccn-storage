"""Post hoc witness search only, no change to originally sampled layouts.
python -B refine.py INPUT_DIR NEW_OUTPUT_JSONL [branch_budget]
Python 3.10+ and numpy. Single-process integer search with fixed node budgets."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import csv,json,sys
from collections import Counter
import numpy as np
def check(ok,msg):
    if not ok:raise ValueError(msg)
def edges(root):
    def rows(f):
        with (root/f).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
    p=rows('population.csv')
    groups=[list(map(int,r['rg_ids'].split(';')))for r in p]
    bad=np.zeros((128,128),dtype=bool)
    for r in rows('rules.csv'):
        if r['grade']=='Incompatible':
            i,j=int(r['rg_a']),int(r['rg_b'])
            bad[i,j]=bad[j,i]=True
    byrow=np.array([bad[g].any(0)for g in groups])
    Z=np.column_stack([byrow[:,g].any(1)for g in groups])
    return Z,{key:np.repeat(np.arange(len(p)),[int(r[key])for r in p])for key in ('all','strict','novel','holdout')}
def bits(mask):
    while mask:
        b=mask&-mask;yield b.bit_length()-1;mask-=b
def core(adj):
    # Repeated dominance in the remaining induced subgraph.
    keep=(1<<len(adj))-1
    undo=[]
    while True:
        seen=[];drop=[]
        for v in sorted(bits(keep),key=lambda x:-(adj[x]&keep).bit_count()):
            q=adj[v]&keep
            for w in seen:
                if q&adj[w]==q:
                    drop.append((v,w));break
            else:seen.append(v)
        if not drop:break
        undo.extend(drop)
        for x,y in drop:keep^=1<<x
    return sorted(bits(keep),key=lambda x:-(adj[x]&keep).bit_count()),undo
def run(r,Z,people,budget):
    ids=people[r['scope']][r['sample']]
    E=Z[np.ix_(ids,ids)]
    np.fill_diagonal(E,False)
    adj=[int.from_bytes(row,'little')for row in np.packbits(E,axis=1,bitorder='little')]
    check(sum(i.bit_count()for i in adj)==2*r['I'],'edges')
    order,undo=core(adj)
    n=len(order)
    graph=[int.from_bytes(row,'little')for row in np.packbits(E[np.ix_(order,order)],axis=1,bitorder='little')]
    allmask=(1<<n)-1
    old=set(r['clique'])
    for x,y in undo:
        if x in old:old.remove(x);old.add(y)
    best=[i for i,u in enumerate(order)if u in old]
    check(len(best)==r['L'],'lift')
    lab=r['colors']
    limit=r['U']
    # Colour-class bounds for maximum clique on the reduced graph.
    nodes=0
    def expand(L,part):
        nonlocal nodes,best
        if nodes>=budget or len(best)==limit:return
        nodes+=1
        if not L:
            if len(part)>len(best):best=part
            return
        q=L;num=0;seq=[]
        while q:
            num+=1;can=q
            while can:
                b=can&-can;x=b.bit_length()-1
                seq.append((x,num));q^=b;can=(can^b)&~graph[x]
        for v,k in reversed(seq):
            if k+len(part)<=len(best) or nodes>=budget or len(best)==limit:return
            expand(L&graph[v],part+[v])
            L^=1<<v
    expand(allmask,[])
    clique_nodes=nodes; searched=[]
    def attempt(k,choice):
        nonlocal nodes
        avail=[(1<<k)-1]*n
        cols=[-1]*n;un=allmask
        for i,x in enumerate(best):
            cols[x]=i;un^=1<<x
            for y in bits(graph[x]):avail[y]&=~(1<<i)
        def solve(left,top):
            nonlocal nodes
            if not left:return True
            if nodes>=budget:return False
            nodes+=1
            v=min(bits(left),key=lambda x:(avail[x].bit_count(),-(graph[x]&left).bit_count(),-graph[x].bit_count()))
            am=avail[v]&((1<<(top+1))-1)
            rest=left^(1<<v)
            ns=list(bits(rest&graph[v]))
            trial=list(bits(am))
            if choice:trial.sort(key=lambda c:sum((avail[u]&1<<c)!=0 for u in ns))
            # If two colours are allowed on exactly the same unassigned
            # vertices, swapping them on just that residual instance maps
            # one completion to the other. Colour names are not site IDs.
            signatures=set()
            for c in trial:
                pattern=tuple(u for u in bits(left) if avail[u]&(1<<c))
                if pattern in signatures:continue
                signatures.add(pattern)
                if nodes>=budget:return False
                bit=1<<c
                changed=[];good=True
                for u in ns:
                    if avail[u]&bit:
                        changed.append(u);avail[u]^=bit
                        if not avail[u]:good=False;break
                cols[v]=c
                if good and solve(rest,max(top,c+1)):return True
                for u in changed:avail[u]|=bit
            return False
        if not solve(un,len(best)):return None
        result=[-1]*len(adj)
        for x,c in zip(order,cols):result[x]=c
        for x,y in reversed(undo):result[x]=result[y]
        return result
    if len(best)<limit:
        for k in range(len(best),limit):
            for tie in (1,0):
                nodes=0
                new=attempt(k,tie)
                searched.append((k,tie,nodes,new is not None))
                if new is not None:
                    lab=new;limit=max(new)+1;break
            if limit<=k:break
    clique=[order[i]for i in best]
    check(len(set(clique))==len(best)and int(E[np.ix_(clique,clique)].sum())==len(best)*(len(best)-1),'clique')
    x=np.asarray(lab)
    check(len(lab)==r['n']and set(lab)==set(range(limit))and not E[x[:,None]==x].any(),'labels')
    ans=dict(scope=r['scope'],n=r['n'],rep=r['rep'],clique=clique,colors=lab,L=len(best),U=limit)
    cert=None
    if len(best)<limit:
        ncert=[cnt for k,t,cnt,ok in searched if k==limit-1 and not ok and cnt<budget]
        check(ncert,("no complete exclusion",r['scope'],r['n'],r['rep']))
        cert=dict(scope=r['scope'],n=r['n'],rep=r['rep'],k=limit-1,core=order,nodes=ncert[0],clique=clique)
    return ans,cert
def main(root,output,budget):
    Z,people=edges(root)
    report=Counter()
    missing=[]
    with (root/'trials.jsonl').open(encoding='utf-8-sig')as h,output.open('x',encoding='utf8',newline='\n')as f:
        for r in map(json.loads,h):
            if r['L']==r['U']:continue
            ans,proof=run(r,Z,people,budget)
            if proof:missing.append(proof)
            report['rows']+=1;report['equal']+=ans['L']==ans['U']
            report['tighter_L']+=ans['L']>r['L'];report['tighter_U']+=ans['U']<r['U']
            f.write(json.dumps(ans,separators=(',',':'))+'\n')
            if report['rows']%25==0:print(report,flush=True)
    with output.with_name('noncolor.jsonl').open('x',encoding='utf8',newline='\n')as f:
        for obj in missing:f.write(json.dumps(obj,separators=(',',':'))+'\n')
    print('PASS',budget,report,'noncolor',len(missing),'nodes',sum(r['nodes'] for r in missing),'max',max(r['nodes'] for r in missing))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 20000)

