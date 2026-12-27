"""Verify all difficult zero-I optima independently on induced subgraphs of the original inventories. No optimisation software."""
from check_trials import prepare,check
from pathlib import Path
import csv,io,json,sys
from collections import Counter
import numpy as np
P=Path(__file__).resolve().parent
def key(r):return r['scope'],r['n'],r['rep']
def exclude(e,cl,k,part):
    # All colors of a clique must differ. Fix its colors by renaming. Give all
    # other vertices every color that does not conflict with the fixed clique.
    check(set(cl)<=set(part)<=set(range(len(e))),"core indices")
    rest=sorted(set(part)-set(cl))
    options={v:((1<<k)-1)^sum(1<<i for i,w in enumerate(cl) if e[v,w]) for v in rest}
    # A contradiction on any induced subproblem suffices. Never infer
    # impossibility from a timeout or from an incomplete set of color choices.
    for cutoff in (k,):
        initial={v:m for v,m in options.items() if m.bit_count()<=cutoff}
        if not initial:continue
        steps=0
        def possible(a):
            nonlocal steps
            steps+=1
            if steps>100000:raise RuntimeError('unresolved branch')
            while a:
                v=min(a,key=lambda x:(a[x].bit_count(),-deg[x],x))
                val=a.pop(v)
                if val==0:return False
                if val&(val-1)==0:
                    for w in a:
                        if e[v,w]:
                            a[w]&=~val
                            if not a[w]:return False
                    continue
                signatures=set()
                while val:
                    opt=val&-val;val-=opt
                    # Colors with identical membership in every remaining list are interchangeable.
                    signature=tuple(w for w in a if a[w]&opt)
                    if signature in signatures:continue
                    signatures.add(signature)
                    b={w:(m&~opt if e[v,w]else m)for w,m in a.items()}
                    if possible(b):return True
                return False
            return True
        deg={v:int(e[v].sum()) for v in initial}
        if not possible(initial):return len(initial)+len(cl),steps
    raise ValueError('found feasible smaller coloring')
def main():
    inp=Path(sys.argv[1])if len(sys.argv)>1 and sys.argv[1]!='--check'else P/'refined.jsonl'
    a=[json.loads(t)for t in inp.read_text('utf-8-sig').splitlines()];d={key(r):r for r in a}
    check(len(d)==len(a)==249,'candidate count')
    nc={key(r):r for r in map(json.loads,(inp.parent/'noncolor.jsonl').read_text('utf-8-sig').splitlines())}
    check(len(nc)==180,'exclusion proof count')
    pools,mat=prepare(P);count=Counter()
    buf=io.StringIO(newline='');out=csv.writer(buf)
    out.writerow(['scope','n','rep','L','U','G','best_clique','K0','subgraph_nodes','branch_calls','proof'])
    with (P/'trials.jsonl').open()as fp:
        for line in fp:
            r=json.loads(line)
            mode='clique';sub=nodes=0;lo=r['L'];best=r['U']
            if r['L']<r['U']:
                q=d.pop(key(r))
                ids=pools[r['scope']][r['sample']]
                e=mat[np.ix_(ids,ids)]==2;np.fill_diagonal(e,False)
                c=np.array(q['colors']);h=q['clique']
                lo=q['L'];best=q['U']
                check(r['L']<=lo<=best<=min(r['U'],r['G']),'bounds')
                check(len(c)==len(e) and set(c)==set(range(best)) and not e[c[:,None]==c].any(),'coloring')
                check(len(set(h))==len(h)==lo and min(h)>=0 and max(h)<len(e) and int(e[np.ix_(h,h)].sum())==lo*(lo-1),'clique')
                if lo<best:
                    proof=nc.pop(key(r))
                    check(proof['k']==best-1 and set(proof['clique'])==set(h),'subgraph proof')
                    sub,nodes=exclude(e,h,best-1,proof['core']);mode='exclusion'
                else:mode='second_clique'
            out.writerow([*key(r),r['L'],r['U'],r['G'],lo,best,sub,nodes,mode])
            count[mode]+=1
    check(not d and not nc and sum(count.values())==5500,'coverage')
    path=P/'minimum.csv'
    if '--check'in sys.argv:check(path.read_bytes().replace(b'\r\n',b'\n')==buf.getvalue().encode('utf-8-sig').replace(b'\r\n',b'\n'),'K0 table')
    elif len(sys.argv)==1:path.write_bytes(buf.getvalue().encode('utf-8-sig'))
    print('PASS additional proofs',dict(count),'original witnesses require check_trials.py')
if __name__=='__main__':main()
